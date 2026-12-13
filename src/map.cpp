#include "map.hpp"

#include "utils.hpp"
#include "msg.hpp"
#include "random.hpp"
#include "scan.hpp"
#include "windows.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <optional>
#include <sys/mman.h>

namespace {
  constexpr size_t min_fit_windows = 50;
  constexpr size_t warn_fit_windows = 100;
  constexpr uint64_t sample_size_reqf = 10;
  constexpr uint64_t min_sample_size = 100;

  // Per-strand Benjamini-Hochberg adjustment of the interval-level p-values.
  void benjamini_hochberg_intervals(vec<record_t>& records_v)
  {
    for (bool is_rc : {false, true}) {
      vec<size_t> idx_v;
      for (size_t i = 0; i < records_v.size(); ++i)
        if (records_v[i].is_rc == is_rc && std::isfinite(records_v[i].p_interval)) idx_v.push_back(i);
      if (idx_v.empty()) continue;

      std::sort(
        idx_v.begin(), idx_v.end(), [&](size_t a, size_t b) { return records_v[a].p_interval < records_v[b].p_interval; });

      const double m = static_cast<double>(idx_v.size());
      double q_min = 1.0;
      for (size_t i = idx_v.size(); i-- > 0;) {
        record_t& r = records_v[idx_v[i]];
        q_min = std::min(q_min, std::min(1.0, r.p_interval * m / static_cast<double>(i + 1)));
        r.q_interval = q_min;
      }
    }
  }

  vec<double> sorted_unique(vec<double> v)
  {
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
    return v;
  }

  // Threshold values as a SIMD lane vector, padded with d_eps in the unused lanes.
  cmlane_t make_dist_th(const vec<threshold_t>& thresholds_v)
  {
    cmlane_t lanes{};
    lanes.fill(d_eps);
    for (size_t i = 0; i < thresholds_v.size(); ++i)
      lanes[i] = thresholds_v[i].distance;
    return lanes;
  }

  struct intext_agg_t
  {
    IntExt<cmlane_t>& fw;
    IntExt<cmlane_t>* rc;

    void operator()(uint64_t bin, uint32_t hd, bool is_rc) const { (is_rc ? *rc : fw).aggregate_mer(hd, bin); }
    void skip_mer(uint64_t bin) const
    {
      fw.skip_mer(bin);
      if (rc) rc->skip_mer(bin);
    }
  };

  inline void write_map_header(std::ostream& sout, bool canonical)
  {
    tsv_row row(sout);
    row("seq")("start")("end")("L");
    if (!canonical) row("strand")("C");
    row("reference")("pi")("threshold")("side")("interval_len")("n_kmers");
    row("d")("d_seq")("d_null")("delta")("d_null_min")("d_null_max")("d_floor")("d_ceiling");
    row("at_floor")("at_ceiling")("p_interval")("q_interval")("p_gamma");
    sout << std::endl;
  }
}

level_result_t level_thresholds(const vec<double>& sample_v,
                                const vec<double>& levels_v,
                                size_t min_samples,
                                double d_floor,
                                double d_ceiling)
{
  level_result_t result;
  if (levels_v.empty() || sample_v.size() < min_samples) {
    result.skip = concat_msg("only ", sample_v.size(), " background windows; at least ", min_samples, " needed");
    return result;
  }

  gamma_cfg_t& cfg = result.gamma_cfg;
  if (!fit_gamma_ml(sample_v, cfg, min_samples, d_floor, d_ceiling)) {
    const size_t ninterior =
      sample_v.size() - static_cast<size_t>(std::llround((cfg.p0 + cfg.p1) * static_cast<double>(sample_v.size())));
    result.skip = ninterior < min_samples ? concat_msg("background fit rejected: ",
                                                       ninterior,
                                                       " interior windows, at least ",
                                                       min_samples,
                                                       " needed (p0=",
                                                       cfg.p0,
                                                       ", p1=",
                                                       cfg.p1,
                                                       ")")
                                          : str("background fit rejected: degenerate distribution between the hurdles");
    return result;
  }
  vec<double> levels = levels_v;
  std::sort(levels.begin(), levels.end()); // tightest pi first
  auto& thresholds_v = result.thresholds_v;
  // Gamma quantiles are capped at the two hurdles. A level inside the floor mass has no
  // continuous lower quantile to place; the upper side can still sit at the ceiling.
  auto place = [&](double pi, bool low) {
    if (low && cfg.p0 > 0.0 && !(pi > cfg.p0)) {
      result.drops_v.push_back({cfg.d_floor, pi, low, concat_msg("floor mass p0=", cfg.p0, " >= pi")});
      return true;
    }
    double t = nanx();
    try {
      t = gamma_quantile(cfg, low ? pi : 1.0 - pi);
    } catch (const std::exception&) {
      return false;
    }
    if (!std::isfinite(t)) return false;
    if (!is_valid_distance(t)) {
      result.drops_v.push_back({t, pi, low, "outside the distance domain"});
    } else if (!(t > cfg.d_floor * (1.0 + 1e-12))) {
      result.drops_v.push_back({t, pi, low, "at or below the estimable floor"});
    } else {
      thresholds_v.push_back({t, pi});
    }
    return true;
  };
  for (const double pi : levels) {
    if (!place(pi, true) || !place(pi, false)) {
      thresholds_v.clear();
      result.skip = "quantile of the background fit is not finite";
      return result;
    }
  }

  std::sort(thresholds_v.begin(), thresholds_v.end(), [](const threshold_t& a, const threshold_t& b) {
    return a.distance < b.distance;
  });
  const auto same_distance = [](const threshold_t& a, const threshold_t& b) { return a.distance == b.distance; };
  thresholds_v.erase(std::unique(thresholds_v.begin(), thresholds_v.end(), same_distance), thresholds_v.end());
  if (thresholds_v.empty()) result.skip = "no threshold lies inside the estimable range";
  return result;
}

IntMap::IntMap(const map_opts& opts, const Sketch& sketch, const vec<qseq_t>& batch_v)
  : opts(opts)
  , sketch(sketch)
  , batch_v(batch_v)
  , k(sketch.get_k())
  , sketch_canonical(sketch.is_canonical())
{
}

void IntMap::build_null(ThreadPool& pool, const vec<double>& spurious_f_v)
{
  if (opts.sample_size == 0) return;

  BackgroundSampler sampler(sketch, batch_v, opts.tau, opts.bin_shift, opts.hdist_th, spurious_f_v);
  const vec<sample_point_t> points = sampler.sample(opts.sample_size, pool);

  bg.null_v.clear();
  for (const sample_point_t& p : points) {
    if (!is_valid_distance(p.d)) continue;
    bg.null_v.push_back(p.d);
  }
  std::sort(bg.null_v.begin(), bg.null_v.end());
  if (bg.null_v.empty()) return;
  bg.d_null = linear_quantile(bg.null_v, 0.5);
  bg.d_min = bg.null_v.front();
  bg.d_max = bg.null_v.back();
  const LLH<double> probe = make_llhf(sketch, opts.hdist_th, spurious_f_v);
  const uint64_t nwinmers = tau_in_bins(opts.tau, opts.bin_shift);
  bg.d_floor = min_estimable_distance(probe, nwinmers);
  bg.d_ceiling = max_estimable_distance(probe, nwinmers);
}

void IntMap::map_sequences(std::ostream& sout, const str& rname, ThreadPool& pool)
{
  auto spurious_f_v = sketch.get_spurious_f(opts.hdist_th);
  build_null(pool, spurious_f_v);
  if (bg.null_v.empty()) {
    report_skip(sout, rname, concat_msg("no valid background windows (sample-size=", opts.sample_size, ")"));
    return;
  }
  if (!place_thresholds(sout, rname)) return;

  const auto dist_th = make_dist_th(bg.thresholds_v);
  const llh_t llhf(k, sketch.get_h(), sketch.get_rho(), opts.hdist_th, dist_th, true, std::move(spurious_f_v));

  {
    std::optional<ext_t> forward, rc;
    for (size_t bix = 0; bix < batch_v.size(); ++bix)
      scan_sequence(llhf, bix, forward, rc);
  }

  benjamini_hochberg_intervals(records_v);

  if (verbose) report_null(rname);
  report_calls(sout, rname);
}

bool IntMap::place_thresholds(std::ostream& sout, const str& rname)
{
  // The bar is a tenth of the windows that survived scoring, and never below min_fit_windows.
  const size_t min_samples = std::max<size_t>(min_fit_windows, bg.null_v.size() / sample_size_reqf);
  vec<lane_drop_t> drops_v;
  if (!opts.thresholds_v.empty()) {
    // Explicit thresholds can be scanned even when the fit for p_gamma is rejected.
    bg.thresholds_v.clear();
    for (double distance : sorted_unique(opts.thresholds_v))
      bg.thresholds_v.push_back({distance});
    (void)fit_gamma_ml(bg.null_v, bg.gamma_cfg, min_samples, bg.d_floor, bg.d_ceiling);
  } else {
    auto result = level_thresholds(bg.null_v, opts.levels_v, min_samples, bg.d_floor, bg.d_ceiling);
    drops_v = std::move(result.drops_v);
    for (const auto& d : drops_v)
      warn_msg(rname, ": pi=", d.pi, ": ", d.low ? "lower" : "upper", " threshold dropped (", d.reason, ")");
    if (!result.skip.empty()) {
      report_skip(sout, rname, result.skip);
      return false;
    }
    bg.thresholds_v = std::move(result.thresholds_v);
    bg.gamma_cfg = result.gamma_cfg;
  }
  warn_unresolvable_lanes(rname);
  if (std::isfinite(bg.gamma_cfg.shape)) {
    const size_t ninterior =
      bg.null_v.size() -
      static_cast<size_t>(std::llround((bg.gamma_cfg.p0 + bg.gamma_cfg.p1) * static_cast<double>(bg.null_v.size())));
    if (ninterior < warn_fit_windows)
      warn_msg(rname,
               ": background fit rests on only ",
               ninterior,
               " interior windows; thresholds are unstable (raise --sample-size)");
  }
  report_lanes(sout, rname, drops_v);
  const size_t nactive = bg.thresholds_v.size();
  if (nactive == 0 || nactive > rwidth)
    error_exit(concat_msg("the threshold set yields ", nactive, " lanes; at most ", rwidth, " fit the register"));
  return true;
}

void IntMap::scan_sequence(const llh_t& llhf, size_t bix, std::optional<ext_t>& forward, std::optional<ext_t>& rc)
{
  const auto& query = batch_v[bix];
  const uint64_t len = query.seq.size();
  if (len < k) {
    warn_msg("query ", query.qid, ": skipped, shorter than the k-mer length (len=", len, ", k=", k, ")");
    return;
  }

  const uint64_t enmers = len - k + 1;
  const uint64_t nbins = ceil_bins(enmers, opts.bin_shift);
  if (nbins < 2) {
    warn_msg(
      "query ", query.qid, ": skipped, fewer than two bins (len=", len, ", bin size=", uint64_t(1) << opts.bin_shift, ")");
    return;
  }
  const uint64_t tau_bin = ceil_bins(opts.tau, opts.bin_shift);
  if (tau_bin > nbins)
    warn_msg("query ", query.qid, ": -l exceeds the query; using the whole query as the minimum interval");
  const uint64_t min_bins = std::min(tau_bin, nbins);

  const auto ctx = make_scan_ctx(sketch, opts.bin_shift, opts.hdist_th);
  const size_t nactive = bg.thresholds_v.size();
  if (!forward || !forward->try_reset(nbins)) forward.emplace(llhf, nbins, nactive);
  auto& fw = *forward;

  if (sketch_canonical) {
    scan_mers_range<true>(ctx, query.seq.data(), 0, enmers, intext_agg_t{fw, nullptr});
  } else {
    if (!rc || !rc->try_reset(nbins)) rc.emplace(llhf, nbins, nactive);
    scan_mers_range<false>(ctx, query.seq.data(), 0, enmers, intext_agg_t{fw, &*rc});
  }

  const double d_fw = fw.prepare();
  const double d_rc = rc ? rc->prepare() : nanx();
  const double d_diff = rc ? strand_diff(d_fw, d_rc) : nanx();

  select_intervals(fw, min_bins);
  score_intervals(fw, llhf, bix, enmers, false, d_fw, d_diff);
  if (rc) {
    select_intervals(*rc, min_bins);
    score_intervals(*rc, llhf, bix, enmers, true, d_rc, d_diff);
  }
}

void IntMap::select_intervals(ext_t& ext, uint64_t min_bins)
{
  candidates_v.clear();
  if (!opts.independent_levels) {
    claim_intervals(ext, min_bins, false);
    claim_intervals(ext, min_bins, true);
    return;
  }

  for (size_t lane : ext.get_thrank_v()) {
    ext.clear_intervals();
    ext.extract_intervals(min_bins, {0, ext.get_nbins()}, lane);
    ext.merge_intervals(opts.chisq, lane);
    const size_t first = candidates_v.size();
    for (const auto& bins : ext.get_intervals_v()) {
      const interval_t core = opts.core ? ext.core(bins, lane) : bins;
      if (opts.core && (core.b - core.a) < min_bins) continue;
      candidates_v.push_back({bins, core, lane});
    }
    if (opts.core) dedup_candidates(first);
  }
}

void IntMap::claim_intervals(ext_t& ext, uint64_t min_bins, bool high)
{
  // Low and high thresholds each claim ranges independently.
  const size_t first = candidates_v.size();
  const uint64_t nbins = ext.get_nbins();
  const auto by_start = [](const candidate_t& a, const candidate_t& b) {
    return a.core.a < b.core.a || (a.core.a == b.core.a && a.core.b < b.core.b);
  };
  for (size_t lane : ext.get_thrank_v()) {
    if (ext.is_high_lane(lane) != high) continue;

    ext.clear_intervals();
    uint64_t start = 0;
    for (size_t i = first; i < candidates_v.size(); ++i) {
      const auto& claimed = candidates_v[i].core;
      if (opts.core && (claimed.b - claimed.a) < min_bins) continue;
      if (claimed.a >= start + min_bins) ext.extract_intervals(min_bins, {start, claimed.a}, lane);
      start = std::max(start, claimed.b);
    }
    if (nbins >= start + min_bins) ext.extract_intervals(min_bins, {start, nbins}, lane);
    ext.merge_intervals(opts.chisq, lane);

    const size_t previous_end = candidates_v.size();
    for (const auto& bins : ext.get_intervals_v()) {
      const interval_t core = opts.core ? ext.core(bins, lane) : bins;
      if (opts.core && (core.b - core.a) < min_bins) continue;
      candidates_v.push_back({bins, core, lane});
    }
    if (candidates_v.size() == previous_end) continue;

    // Merge this lane's claims into the sorted range for this side.
    // Trimming can collapse  overlapping calls onto one core, so drop the exact repeats first.
    if (opts.core) dedup_candidates(previous_end);
    auto added = candidates_v.begin() + previous_end;
    std::sort(added, candidates_v.end(), by_start);
    std::inplace_merge(candidates_v.begin() + first, added, candidates_v.end(), by_start);
  }
}

void IntMap::dedup_candidates(size_t first)
{
  const auto by_core = [](const candidate_t& a, const candidate_t& b) {
    return a.core.a < b.core.a || (a.core.a == b.core.a && a.core.b < b.core.b);
  };
  const auto same_core = [](const candidate_t& a, const candidate_t& b) { return a.core == b.core; };
  auto begin = candidates_v.begin() + first;
  std::sort(begin, candidates_v.end(), by_core);
  candidates_v.erase(std::unique(begin, candidates_v.end(), same_core), candidates_v.end());
}

void IntMap::score_intervals(ext_t& ext,
                             const llh_t& llhf,
                             size_t bix,
                             uint64_t enmers,
                             bool is_rc,
                             double d_seq,
                             double d_diff)
{
  const char strand = report_strand(is_rc, d_diff);
  for (const auto& candidate : candidates_v) {
    const auto counts = ext.counts(candidate.core);
    if (counts.v == 0) ++nunmapped;
    double nll_mle = nanx();
    const double d = counts.v == 0 ? nanx() : llhf.mle(counts.hist.data(), counts.u, &nll_mle);
    double p_interval = nanx();
    if (is_valid_distance(d) && is_valid_distance(bg.d_null)) {
      const double nll_bg = llhf.nll(bg.d_null, counts.hist.data(), counts.u);
      p_interval = lr_pvalue(likelihood_ratio_statistic(nll_bg, nll_mle));
    }

    const interval_t coords = bins_to_coord(candidate.core, opts.bin_shift, enmers, k);
    records_v.push_back(
      {bix, coords, candidate.lane, is_rc, strand, d, d_seq, p_interval, nanx(), gamma_pvalue(d, bg.gamma_cfg)});
  }
}

void IntMap::report_skip(std::ostream& sout, const str& rname, const str& why) const
{
  warn_msg(rname, ": skipped, ", why);
  meta_row meta(sout, "skipped", rname);
  meta.value("-").value(why);
}

void IntMap::report_lanes(std::ostream& sout, const str& rname, const vec<lane_drop_t>& drops_v) const
{
  for (const auto& threshold : bg.thresholds_v) {
    meta_row meta(sout, "threshold", rname);
    meta.value(threshold.distance <= bg.d_null ? "low" : "high").value(threshold.distance).value(threshold.pi);
  }
  for (const lane_drop_t& d : drops_v) {
    meta_row meta(sout, "dropped", rname);
    meta.value(d.low ? "low" : "high").value(d.distance).value(d.pi).value(d.reason);
  }
}

void IntMap::warn_unresolvable_lanes(const str& rname) const
{
  for (const auto& threshold : bg.thresholds_v) {
    const double t = threshold.distance;
    if (std::isfinite(bg.d_floor) && !(t > bg.d_floor * (1.0 + 1e-12)))
      warn_msg(rname, ": threshold=", t, " is at or below the estimable floor (", bg.d_floor, "); expect no calls");
    else if (std::isfinite(bg.d_ceiling) && t > bg.d_ceiling)
      warn_msg(rname,
               ": threshold=",
               t,
               " is above the window ceiling (",
               bg.d_ceiling,
               "); only intervals longer than -l can reach it");
  }
}

void IntMap::report_null(const str& rname) const
{
  info_msg("[",
           rname,
           "] null: n=",
           bg.null_v.size(),
           " d_null=",
           bg.d_null,
           " d_min=",
           bg.d_min,
           " d_max=",
           bg.d_max,
           " d_floor=",
           bg.d_floor,
           " d_ceiling=",
           bg.d_ceiling);
  if (std::isfinite(bg.gamma_cfg.shape)) {
    info_msg("[",
             rname,
             "] hurdle gamma: shape=",
             bg.gamma_cfg.shape,
             " scale=",
             bg.gamma_cfg.scale,
             " p0=",
             bg.gamma_cfg.p0,
             " p1=",
             bg.gamma_cfg.p1,
             " (",
             bg.gamma_cfg.via_ml ? "ml" : "mom",
             ")");
  } else {
    // Only reachable with --thresholds; the levels path skips the reference when the fit fails.
    info_msg("[", rname, "] hurdle gamma rejected; p_gamma unavailable");
  }
}

void IntMap::report_calls(std::ostream& sout, const str& rname) const
{
  size_t ncalls = 0;
  for (const auto& r : records_v) {
    write_call(sout, rname, r);
    if (is_valid_distance(r.d)) ++ncalls;
  }
  verbose_msg("[", rname, "] calls: ", ncalls, " / ", records_v.size(), " candidates");
}

// One output row; the column order is the one `write_map_header` declares. An interval with no valid
// distance still reports its coordinates and the sequence-level columns, with NA elsewhere.
void IntMap::write_call(std::ostream& sout, const str& rname, const record_t& r) const
{
  const uint64_t interval_len = r.seq_iv.b - r.seq_iv.a + 1;
  const uint64_t nkmers = interval_len >= k ? interval_len - k + 1 : 0;

  tsv_row row(sout);
  const auto& query = batch_v[r.bix];
  const auto& threshold = bg.thresholds_v[r.th_ix];
  row(query.qid)(r.seq_iv.a)(r.seq_iv.b)(query.seq.size());
  if (!sketch_canonical) {
    row(r.is_rc ? '-' : '+');
    if (r.strand == '.')
      row("NA");
    else
      row(r.strand == '+' ? 1u : 0u);
  }
  row(rname)(threshold.pi)(threshold.distance)(is_high_side(threshold.distance, r.d_seq) ? "high" : "low");
  row(interval_len)(nkmers);

  if (!is_valid_distance(r.d)) {
    row("NA")(r.d_seq)(bg.d_null)("NA")(bg.d_min)(bg.d_max)(bg.d_floor)(bg.d_ceiling);
    row(0u)(0u)("NA")("NA")(0.0);
  } else {
    const uint32_t at_floor = std::isfinite(bg.d_floor) && r.d <= bg.d_floor * (1.0 + 1e-9) + 1e-12 ? 1 : 0;
    const uint32_t at_ceiling = std::isfinite(bg.d_ceiling) && r.d >= bg.d_ceiling * (1.0 - 1e-9) ? 1 : 0;
    row(r.d)(r.d_seq)(bg.d_null)(r.d - bg.d_null)(bg.d_min)(bg.d_max)(bg.d_floor)(bg.d_ceiling);
    row(at_floor)(at_ceiling)(r.p_interval)(r.q_interval)(r.p_gamma);
  }
  sout << '\n';
}

// LLH is used by dist.cpp, intext.cpp and roll.cpp as well, but there is no llh.cpp, so its only
// explicit instantiation lives here and every TU links against these two definitions.
template class LLH<double>;
template class LLH<cmlane_t>;

BackgroundSampler::BackgroundSampler(const Sketch& sketch,
                                     const vec<qseq_t>& batch_v,
                                     uint64_t tau,
                                     uint64_t bin_shift,
                                     uint32_t hdist_th,
                                     const vec<double>& spurious_f_v)
  : sketch(sketch)
  , batch_v(batch_v)
  , hdist_th(hdist_th)
  , tau(tau)
  , bin_shift(bin_shift)
  , nwinmers(tau_in_bins(tau, bin_shift))
  , llhf(make_llhf(sketch, hdist_th, spurious_f_v))
{
  sketch_canonical = sketch.is_canonical();
}

vec<sample_point_t> BackgroundSampler::sample(uint64_t sample_size, ThreadPool& pool)
{
  plan(sample_size);
  evaluate(pool);
  return std::move(points_v);
}

void BackgroundSampler::plan(uint64_t sample_size)
{
  points_v.clear();
  batches_v.clear();

  auto append = [&](uint64_t bix, const window_plan_t::source_t& src) {
    batch_t b;
    b.bix = bix;
    b.enmers = src.enmers;
    b.point0 = points_v.size();
    b.nsamples = src.starts_v.size();
    for (const uint64_t start : src.starts_v) {
      sample_point_t p;
      p.bix = bix;
      p.start = start;
      points_v.push_back(p);
    }
    batches_v.push_back(b);
  };

  vec<uint64_t> source_lens_v(batch_v.size());
  for (size_t i = 0; i < batch_v.size(); ++i)
    source_lens_v[i] = batch_v[i].seq.size();

  // One global sample, spread over the whole batch.
  const window_plan_t wp = make_window_plan(source_lens_v, sketch.get_k(), tau, bin_shift, sample_size, gen);
  for (const window_plan_t::source_t& src : wp.sources_v)
    append(src.bix, src);
}

void BackgroundSampler::evaluate(ThreadPool& pool)
{
  const scan_ctx_t ctx = make_scan_ctx(sketch, 0, hdist_th);

  // Overlapping windows of a source form a run, scanned once into a byte per k-mer.
  struct run_t
  {
    uint64_t bix;
    uint64_t enmers;
    uint64_t j0, j1;
    uint64_t off;
  };
  vec<run_t> runs_v;
  vec<size_t> run_ix_v(points_v.size());
  for (const batch_t& b : batches_v) {
    for (uint64_t s = 0; s < b.nsamples; ++s) {
      const uint64_t jx = points_v[b.point0 + s].start << bin_shift;
      const uint64_t jy = std::min(jx + nwinmers, b.enmers);
      run_t* last = (s == 0) ? nullptr : &runs_v.back();
      if (last && jx >= last->j0 && jx < last->j1)
        last->j1 = std::max(last->j1, jy);
      else
        runs_v.push_back({b.bix, b.enmers, jx, jy, 0});
      run_ix_v[b.point0 + s] = runs_v.size() - 1;
    }
  }
  uint64_t nbytes = 0;
  for (run_t& r : runs_v) {
    r.off = nbytes;
    nbytes += r.j1 - r.j0;
  }
  vec<uint8_t> hd_fw_v(nbytes, block_scan_t::ambiguous);
  vec<uint8_t> hd_rc_v(sketch_canonical ? 0 : nbytes, block_scan_t::ambiguous);

  // Pieces of a run write disjoint bytes.
  constexpr uint64_t piece_mers = uint64_t(1) << 16;
  struct piece_t
  {
    size_t run;
    uint64_t j0, j1;
  };
  vec<piece_t> pieces_v;
  for (size_t ri = 0; ri < runs_v.size(); ++ri)
    for (uint64_t j = runs_v[ri].j0; j < runs_v[ri].j1; j += piece_mers)
      pieces_v.push_back({ri, j, std::min(j + piece_mers, runs_v[ri].j1)});

  pool.parallel_for(pieces_v.size(), 1, [&](uint64_t pi) {
    const piece_t& p = pieces_v[pi];
    const run_t& r = runs_v[p.run];
    const char* cseq = batch_v[r.bix].seq.data();
    const block_scan_t scanner{hd_fw_v.data() + r.off, sketch_canonical ? nullptr : hd_rc_v.data() + r.off, r.j0, hdist_th};
    if (sketch_canonical)
      scan_mers_range<true>(ctx, cseq, p.j0, p.j1, scanner);
    else
      scan_mers_range<false>(ctx, cseq, p.j0, p.j1, scanner);
  });

  const uint32_t nworkers = pool.size();
  const uint64_t npoints = points_v.size();
  const uint64_t nper = std::max<uint64_t>(4, (npoints + nworkers * 4 - 1) / (nworkers * 4));
  pool.parallel_for((npoints + nper - 1) / nper, 1, [&](uint64_t ti) {
    window_counts_t fw(hdist_th), rc(hdist_th);
    const auto count = [](const uint8_t* hd, uint64_t n, window_counts_t& agg) {
      agg.clear();
      for (uint64_t j = 0; j < n; ++j)
        if (hd[j] != block_scan_t::ambiguous) agg(0, hd[j], false);
    };
    for (uint64_t px = ti * nper; px < std::min(npoints, (ti + 1) * nper); ++px) {
      sample_point_t& p = points_v[px];
      const run_t& r = runs_v[run_ix_v[px]];
      const uint64_t jx = p.start << bin_shift;
      const uint64_t n = std::min(jx + nwinmers, r.enmers) - jx;
      const uint64_t at = r.off + (jx - r.j0);
      count(hd_fw_v.data() + at, n, fw);
      if (sketch_canonical) {
        p.d = llhf.mle(fw.hist(), fw.u);
      } else {
        count(hd_rc_v.data() + at, n, rc);
        p.d = select_strand_distance(llhf.mle(fw.hist(), fw.u), llhf.mle(rc.hist(), rc.u)).first;
      }
    }
  });
}

bool MapSC::validate_configuration()
{
  bool is_valid = true;
  auto require = [&](bool condition, const auto&... msg) {
    if (condition) return;
    is_valid = false;
    error_msg(msg...);
  };

  is_valid &= check_input_type(query_path, input_type::sequence, "Query");
  is_valid &= check_input_type(sketch_path, input_type::container, "Reference");

  require(params.hdist_th <= hdist_bound, "--hdist-th must be in [0, ", hdist_bound, "]; got ", params.hdist_th);
  if (!params.thresholds_v.empty()) {
    // --thresholds replaces --levels: the distances are given, so there is no tail budget to
    // check, only the lane count, the distance domain and uniqueness.
    const vec<double>& th_v = params.thresholds_v;
    require(th_v.size() <= max_thresholds, "--thresholds must have at most ", max_thresholds, " values; got ", th_v.size());
    require(std::all_of(th_v.begin(), th_v.end(), [](double t) { return t > LB && t < UB; }),
            "--thresholds must be in (",
            LB,
            ", ",
            UB,
            ")");
    require(sorted_unique(th_v).size() == th_v.size(), "--thresholds values must be unique");
  } else {
    const vec<double>& levels_v = params.levels_v;
    require(!levels_v.empty(), "--levels is required");
    require(levels_v.size() <= max_levels, "--levels must have at most ", max_levels, " values; got ", levels_v.size());
    for (size_t i = 0; i < levels_v.size(); ++i)
      require(levels_v[i] > 1e-8 && levels_v[i] < 0.5, "--levels[", i, "] must be in (1e-8, 0.5); got ", levels_v[i]);
    require(sorted_unique(levels_v).size() == levels_v.size(), "--levels values must be unique");
    for (const double pi : levels_v) {
      const double expected = static_cast<double>(params.sample_size) * pi;
      if (expected < 1.0) warn_msg("Only ~", expected, " windows at level ", pi, "; raise --sample-size");
    }
  }

  require(
    params.sample_size >= min_sample_size, "--sample-size must be at least ", min_sample_size, "; got ", params.sample_size);
  if (!validate_binning(params.bin_shift, params.tau)) return false;
  const uint64_t bin_size = uint64_t(1) << params.bin_shift;
  const uint64_t tau_bin = ceil_bins(params.tau, params.bin_shift);
  if (bin_size > 1 && tau_bin * bin_size != params.tau)
    warn_msg(
      "-l ", params.tau, " is rounded up to ", tau_bin * bin_size, " k-mers: intervals span whole bins of ", bin_size);
  require(tau_bin >= 2, "-l must span at least two bins of ", bin_size, " k-mers; got ", params.tau);
  return is_valid;
}

void MapSC::map()
{
  const Container file(sketch_path);
  const uint32_t nsketches = file.size();

  QSeq qs(query_path, std::numeric_limits<uint64_t>::max());
  while (qs.read_next_batch()) {
  }
  const vec<qseq_t>& batch_v = qs.get_batch_v();

  open_output(output_file, output_path, output_stream);
  set_output_precision(*output_stream);
  write_provenance(*output_stream);
  write_map_header(*output_stream, file.get_config().canonical);

  ThreadPool pool(num_threads);
  info_msg(
    "Mapping ", batch_v.size(), " query sequence(s) against ", nsketches, " sketch(es) with ", pool.size(), " thread(s)");
  init_thread_rng(1);

  uint64_t nunmapped = 0;
  for (uint32_t i = 0; i < nsketches; ++i) {
    const Sketch sketch = file.open(i, SketchLoad::Buckets);
    IntMap intmap(params, sketch, batch_v);
    intmap.map_sequences(*output_stream, sketch.get_rname(), pool);
    nunmapped += intmap.get_nunmapped();

    const scentry& e = file.get_entry(i);
    file.advise(e.offset, e.len, MADV_DONTNEED);
    progress_continue("Mapped sketch", i + 1, nsketches);
  }
  progress_done();

  if (nunmapped > 0) info_msg("Unmapped intervals (no k-mer hits): ", nunmapped, " (distance reported as NA)");
}

MapSC::MapSC(CLI::App& sc)
{
  sc.validate_optional_arguments();
  params.levels_v = {0.01, 0.001, 0.0001};

  sc.add_option("query-path", query_path, "Query FASTA/FASTQ file <path> or URL (gzip compatible)")
    ->required()
    ->check(url_validator | CLI::ExistingFile);
  sc.add_option("sketch-path", sketch_path, "Reference sketch <path>")->required()->check(CLI::ExistingFile);
  sc.add_option(
      "-l", params.tau, "Window and minimum interval length in k-mers, also used for background; rounded to whole bins")
    ->required()
    ->check(CLI::PositiveNumber);
  sc.add_option("-b,--bin-shift",
                params.bin_shift,
                "Bin width as pow(2, b); higher is faster and uses less memory butapproximates coordinates [3]");
  sc.add_option("--hdist-th", params.hdist_th, "Maximum Hamming distance for a k-mer to match [3]");
  // The Number checks on --levels and --thresholds end each list at the first non-number, so the
  // positionals after it are not swallowed; the ranges are validated in validate_configuration.
  auto* levels_opt =
    sc.add_option("--levels", params.levels_v, "Tail probabilities for adaptive thresholds [0.01 0.001 0.0001]")
      ->expected(1, max_levels)
      ->check(CLI::Number);
  sc.add_option("--thresholds", params.thresholds_v, "Explicit distance thresholds; one lane each")
    ->expected(1, max_thresholds)
    ->check(CLI::Number)
    ->excludes(levels_opt);
  sc.add_option("--sample-size", params.sample_size, "Background windows sampled per reference [1000]")
    ->check(CLI::NonNegativeNumber);
  sc.add_option("--chisq", params.chisq, "Chi-square threshold for merging overlapping intervals [33.00051]")
    ->check(CLI::NonNegativeNumber);
  sc.add_flag(
    "--independent-levels", params.independent_levels, "Enumerate every level independently instead of filling gaps [off]");
  sc.add_flag("--core", params.core, "Collapse intervals onto their cores, without flanking regions [off]");
  sc.add_option("-o,--output,--output-path", output_path, "Write output to a file at <path> (use - for stdout) [stdout]");
  sc.callback([&]() {
    if (!validate_configuration()) exit_failure();
  });
}
