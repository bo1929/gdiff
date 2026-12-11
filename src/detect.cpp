#include "detect.hpp"

#include "bgamma.hpp"
#include "msg.hpp"
#include "qpack.hpp"
#include "random.hpp"
#include "rqseq.hpp"
#include "scan.hpp"
#include "tpool.hpp"
#include "utils.hpp"
#include "windows.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <random>
#include <sys/mman.h>
#include <utility>

namespace {

  constexpr size_t min_fit_windows = 50;
  constexpr size_t warn_fit_windows = 100;
  constexpr uint64_t sample_size_reqf = 10;
  constexpr uint64_t min_sample_size = 100;
  constexpr double exact_match_epsilon = 1e-12;

  constexpr double probe_eps = 1e-5;

  struct scan_agg_t
  {
    IntExt<double>& fw;
    IntExt<double>* rc;
    uint64_t bin_offset = 0;

    void operator()(uint64_t bin, uint32_t hd, bool is_rc) const { (is_rc ? *rc : fw).aggregate_mer(hd, bin + bin_offset); }
    void skip_mer(uint64_t bin) const
    {
      fw.skip_mer(bin + bin_offset);
      if (rc) rc->skip_mer(bin + bin_offset);
    }
  };

  uint64_t starts_in(interval_t bins, uint64_t bin_shift, uint64_t enmers)
  {
    const uint64_t left = bins.a << bin_shift;
    const uint64_t right = std::min(bins.b << bin_shift, enmers);
    return right > left ? right - left : 0;
  }

  uint64_t callable_starts(const IntExt<double>& ext, uint64_t enmers, uint64_t bin_shift)
  {
    uint64_t n = 0;
    for (const interval_t& segment : ext.segments())
      n += starts_in(segment, bin_shift, enmers);
    return n;
  }

  vec<interval_t> free_ranges(const vec<interval_t>& selected_v, interval_t range, uint64_t min_bins)
  {
    vec<interval_t> free_v;
    uint64_t cursor = range.a;
    for (const interval_t& selected : selected_v) {
      if (selected.b <= cursor) continue;
      if (selected.a >= range.b) break;
      const uint64_t end = std::min(selected.a, range.b);
      if (end > cursor && end - cursor >= min_bins) free_v.push_back({cursor, end});
      cursor = std::max(cursor, selected.b);
      if (cursor >= range.b) break;
    }
    if (cursor < range.b && range.b - cursor >= min_bins) free_v.push_back({cursor, range.b});
    return free_v;
  }

  struct window_values_t
  {
    vec<double> d_v;
    uint64_t nempty = 0;
    uint64_t nmiss = 0;
    uint64_t ninvalid = 0;

    void add(const counts_t& counts, const LLH<double>& llh)
    {
      if (counts.v == 0) {
        if (counts.u == 0)
          ++nempty;
        else
          ++nmiss;
        return;
      }
      const double d = llh.mle(counts.hist.data(), counts.u);
      if (!is_valid_distance(d)) {
        ++ninvalid;
        return;
      }
      d_v.push_back(d);
    }

    [[nodiscard]] bmodel_t fit(const LLH<double>& llh, double d_floor, double d_ceiling, uint64_t sample_size) const
    {
      const size_t n = std::min<size_t>(sample_size, d_v.size());
      vec<double> sample_v(n);
      std::mt19937 rng(seed);
      std::sample(d_v.begin(), d_v.end(), sample_v.begin(), n, rng);
      std::sort(sample_v.begin(), sample_v.end());

      bmodel_t model;
      model.n = d_v.size() + nempty + nmiss + ninvalid;
      model.nfinite = d_v.size();
      model.nmiss = nmiss;
      model.nempty = nempty;
      model.ninvalid = ninvalid;
      const size_t min_above = std::max<size_t>(min_fit_windows, sample_v.size() / sample_size_reqf);
      model.fit(std::move(sample_v), d_floor, d_ceiling, min_above);
      return model;
    }

    void merge(const window_values_t& other)
    {
      d_v.insert(d_v.end(), other.d_v.begin(), other.d_v.end());
      nempty += other.nempty;
      nmiss += other.nmiss;
      ninvalid += other.ninvalid;
    }
  };

  vec<uint64_t>
  sample_windows(const IntExt<double>& ext, uint64_t max_end_bin, uint64_t tau_eff, uint64_t step_bins, uint64_t phase)
  {
    vec<uint64_t> bins_v;
    for (const interval_t& segment : ext.segments()) {
      for (uint64_t bin = segment.a + phase; bin + tau_eff <= segment.b; bin += step_bins) {
        if (bin + tau_eff > max_end_bin) break;
        bins_v.push_back(bin);
      }
    }
    return bins_v;
  }

  vec<interval_t> intervals_at(IntExt<double>& ext,
                               const probe_t& thr,
                               double d_seq,
                               const vec<interval_t>& ranges_v,
                               uint64_t tau_eff,
                               double chisq)
  {
    const double bind_d_seq = thr.exact ? std::max(d_seq, thr.distance + exact_match_epsilon) : d_seq;
    ext.bind(thr.distance, bind_d_seq);
    for (const interval_t& range : ranges_v)
      ext.extract_intervals(tau_eff, range);
    ext.merge_intervals(chisq);
    return ext.get_intervals_v();
  }

  double max_probe_stretch(uint32_t nprobes)
  {
    if (nprobes < 2) return 2.0;
    const uint32_t r = std::max(nprobes, 4u);
    const double denominator = static_cast<double>((uint64_t{1} << (r + 1)) - 1);
    const double first = 1.0 / denominator;
    const double last = static_cast<double>((uint64_t{1} << nprobes) - 1) / denominator;
    return (1.0 - first) / (last - first);
  }

  vec<double> grid_fractions(uint32_t nprobes, double probe_stretch)
  {
    const uint32_t r = std::max(nprobes, 4u);
    const double denominator = static_cast<double>((uint64_t{1} << (r + 1)) - 1);
    vec<double> base_v;
    base_v.reserve(nprobes);
    for (uint32_t k = 1; k <= nprobes; ++k)
      base_v.push_back(static_cast<double>((uint64_t{1} << k) - 1) / denominator);

    const double first = base_v.front();
    vec<double> fractions_v;
    fractions_v.reserve(nprobes);
    for (const double fraction : base_v)
      fractions_v.push_back(first + (probe_stretch * (fraction - first)));
    return fractions_v;
  }

  void
  append_automatic(vec<probe_t>& thresholds_v, double boundary, double d_seq, bool rc, side s, const vec<double>& fractions_v)
  {
    if (!is_valid_distance(boundary) || !is_valid_distance(d_seq)) return;
    if (std::abs(boundary - d_seq) <= probe_eps) return;
    if (s == side::high ? !(boundary > d_seq) : !(boundary < d_seq)) return;

    bool have_last = false;
    double last = nanx();
    for (const double fraction : fractions_v) {
      const double distance = boundary + ((d_seq - boundary) * fraction);
      if (!is_valid_distance(distance)) continue;
      if (s == side::high ? !(distance > d_seq) : !(distance < d_seq)) continue;
      if (have_last && std::abs(distance - last) <= probe_eps) continue;
      thresholds_v.push_back({distance, rc, s});
      last = distance;
      have_last = true;
    }
  }

  const char* side_name(side s) { return s == side::low ? "low" : "high"; }

  struct query_info_t
  {
    str qid;
    uint64_t len = 0;
    uint64_t enmers = 0;
  };

  struct seq_scan_t
  {
    size_t qix = 0;
    double d_fw = nanx();
    double d_rc = nanx();
  };

  struct contig_result_t
  {
    window_values_t fw;
    window_values_t rc;
    vec<detection_t> detections_v;
    seq_scan_t seq;
  };

  struct reference_t
  {
    Sketch sketch;
    LLH<double> llh;
    double d_floor = nanx();
    double d_ceiling = nanx();
    window_values_t values_fw;
    window_values_t values_rc;
    vec<detection_t> detections_v;
    vec<seq_scan_t> seq_scans_v;
  };

  struct query_enmers_t
  {
    std::optional<uint64_t> enmers;
    str reason;
  };

  query_enmers_t query_enmers(const qseq_t& query, uint32_t k, const detect_opts& opts, uint64_t tau_eff)
  {
    const uint64_t length = query.seq.size();
    if (length < k) {
      const str reason = concat_msg("shorter than the k-mer length (len=", length, ", k=", k, ")");
      warn_msg("query ", query.qid, ": skipped, ", reason);
      return {std::nullopt, reason};
    }
    const uint64_t enmers = length - k + 1;
    const uint64_t nbins = ceil_bins(enmers, opts.bin_shift);
    if (nbins < 2) {
      const str reason = concat_msg("fewer than two bins (len=", length, ", bin size=", uint64_t(1) << opts.bin_shift, ")");
      warn_msg("query ", query.qid, ": skipped, ", reason);
      return {std::nullopt, reason};
    }
    if (tau_eff > nbins) {
      const str reason = "-l exceeds the query; no interval of that length fits";
      warn_msg("query ", query.qid, ": skipped, ", reason);
      return {std::nullopt, reason};
    }
    return {enmers, {}};
  }

  bool needs_tail(const vec<detection_t>& detections_v, bool rc)
  {
    return std::any_of(detections_v.begin(), detections_v.end(), [&](const detection_t& di) {
      return di.rc == rc && is_valid_distance(di.d);
    });
  }

  void put_num(tsv_row& row, double value)
  {
    if (!std::isfinite(value))
      row("NA");
    else
      row(value);
  }

  void write_header(std::ostream& os, bool canonical)
  {
    tsv_row row(os);
    row("seq")("start")("end")("L");
    if (!canonical) row("strand")("C");
    row("reference")("threshold")("side")("d")("d_seq")("p_tail");
    os << '\n';
  }

  // The estimable model bounds for this reference: the floor (all matches) and the ceiling
  // (one hit at --hdist-th, everything else a miss).
  void write_bounds(std::ostream& os, const reference_t& ref)
  {
    meta_row meta(os, "bounds", ref.sketch.get_rname());
    meta.value(ref.d_floor).value(ref.d_ceiling);
  }

  void warn_tail(const str& rname, const bmodel_t& model, bool needed)
  {
    const auto emit = [&](const str& why) {
      if (needed)
        warn_msg(why);
      else
        verbose_msg(why);
    };
    if (!model.ok) {
      emit(concat_msg(
        "[", rname, "] tail fit rejected: ", model.nfinite, " finite windows, ", model.nmiss, " without hits; tail is NA"));
      return;
    }
    verbose_msg("[",
                rname,
                "] tail fit: p0=",
                model.p0,
                " p1=",
                model.p1,
                " shape=",
                model.shape,
                " scale=",
                model.scale,
                " interior=",
                model.nabove,
                " finite=",
                model.nfinite,
                " miss=",
                model.nmiss,
                " empty=",
                model.nempty,
                " invalid=",
                model.ninvalid);
    if (model.nabove < warn_fit_windows)
      emit(concat_msg(
        "[", rname, "] tail fit rests on only ", model.nabove, " interior windows; tail is unstable (raise --sample-size)"));
  }

  void warn_unreachable_thresholds(const reference_t& ref, const detect_opts& opts)
  {
    if (opts.thresholds_v.empty()) return;
    for (const double distance : opts.thresholds_v) {
      if (distance == 0.0) continue;
      if (std::isfinite(ref.d_floor) && !(distance > ref.d_floor * (1.0 + 1e-12)))
        warn_msg(ref.sketch.get_rname(),
                 ": threshold=",
                 distance,
                 " is at or below the estimable floor (",
                 ref.d_floor,
                 "); expect no calls");
      else if (std::isfinite(ref.d_ceiling) && distance > ref.d_ceiling)
        warn_msg(ref.sketch.get_rname(),
                 ": threshold=",
                 distance,
                 " is above the window ceiling (",
                 ref.d_ceiling,
                 "); only intervals longer than -l can reach it");
    }
  }

  void record_values(window_values_t& values_fw,
                     window_values_t* values_rc,
                     const LLH<double>& llh,
                     const query_scan_t& scan,
                     const vec<uint64_t>& bins_v,
                     uint64_t tau_eff)
  {
    for (const uint64_t bin : bins_v) {
      const interval_t bins{bin, bin + tau_eff};
      values_fw.add(scan.fw.counts(bins), llh);
      if (values_rc && scan.rc) values_rc->add(scan.rc->counts(bins), llh);
    }
  }

  reference_t load_reference(const Container& file, uint32_t i, const detect_opts& opts, uint64_t tau)
  {
    Sketch sketch = file.open(i, SketchLoad::Buckets);
    LLH<double> llh = make_llhf(sketch, opts.hdist_th, sketch.get_spurious_f(opts.hdist_th));
    const double d_floor = min_estimable_distance(llh, tau);
    const double d_ceiling = max_estimable_distance(llh, tau);
    return {std::move(sketch), std::move(llh), d_floor, d_ceiling, {}, {}, {}, {}};
  }

  bool write_detection(std::ostream& os,
                       const detection_t& di,
                       const query_info_t& query,
                       const reference_t& ref,
                       const bmodel_t& model_fw,
                       const bmodel_t& model_rc,
                       bool canonical,
                       uint32_t k,
                       uint64_t bin_shift,
                       double tail_prob)
  {
    const bmodel_t& model = di.rc ? model_rc : model_fw;
    double tail = nanx();
    if (is_valid_distance(di.d)) {
      tail = model.tail(di.side == side::high, di.d);
    } else if (model.ok) {
      tail = di.side == side::high ? model.p1 : 1.0;
    }

    const double tail_for_filter = std::isfinite(tail) ? tail : 0.0;
    if (tail_for_filter > tail_prob) return false;

    const interval_t coords = bins_to_coord(di.core, bin_shift, query.enmers, k);
    tsv_row row(os);
    row(query.qid)(coords.a)(coords.b)(query.len);
    if (!canonical) {
      row(di.rc ? '-' : '+');
      if (di.strand == '.')
        row("NA");
      else
        row(di.strand == '+' ? 1u : 0u);
    }
    row(ref.sketch.get_rname())(di.distance)(side_name(di.side));
    put_num(row, di.d);
    put_num(row, di.d_seq);
    put_num(row, tail);
    os << '\n';
    return true;
  }

  bool write_contig(std::ostream& os,
                    const seq_scan_t& seq,
                    const query_info_t& query,
                    const reference_t& ref,
                    const bmodel_t& model_fw,
                    const bmodel_t& model_rc,
                    bool canonical,
                    double tail_prob)
  {
    double d = nanx();
    bool rc = false;
    if (canonical) {
      d = seq.d_fw;
    } else if (is_valid_distance(seq.d_fw) && (!is_valid_distance(seq.d_rc) || seq.d_fw <= seq.d_rc)) {
      d = seq.d_fw;
    } else {
      d = seq.d_rc;
      rc = true;
    }
    if (!is_valid_distance(d)) return false;

    const bmodel_t& model = rc ? model_rc : model_fw;
    if (!model.ok) return false;

    const double tails[2] = {model.tail(false, d), model.tail(true, d)};
    bool wrote = false;
    for (size_t ix = 0; ix < 2; ++ix) {
      const side s = ix == 0 ? side::low : side::high;
      const double tail = tails[ix];
      if (!std::isfinite(tail) || tail < 0.0 || tail > 1.0 || tail > tail_prob) continue;

      tsv_row row(os);
      row(query.qid)(1)(query.len)(query.len);
      if (!canonical) {
        row(rc ? '-' : '+');
        row(1u); // the selected strand is the closer one
      }
      row(ref.sketch.get_rname())("NA")(side_name(s));
      put_num(row, d);
      put_num(row, d);
      put_num(row, tail);
      os << '\n';
      wrote = true;
    }
    return wrote;
  }

  uint64_t write_reference(std::ostream& os,
                           const reference_t& ref,
                           const vec<query_info_t>& queries_v,
                           bool canonical,
                           uint32_t k,
                           const detect_opts& opts)
  {
    const bmodel_t model_fw = ref.values_fw.fit(ref.llh, ref.d_floor, ref.d_ceiling, opts.sample_size);
    const bmodel_t model_rc =
      canonical ? bmodel_t{} : ref.values_rc.fit(ref.llh, ref.d_floor, ref.d_ceiling, opts.sample_size);
    write_bounds(os, ref);
    warn_tail(ref.sketch.get_rname(), model_fw, needs_tail(ref.detections_v, false));
    if (!canonical) warn_tail(ref.sketch.get_rname(), model_rc, needs_tail(ref.detections_v, true));

    uint64_t ndetection = 0;
    for (const detection_t& di : ref.detections_v)
      if (write_detection(os, di, queries_v[di.qix], ref, model_fw, model_rc, canonical, k, opts.bin_shift, opts.tail_prob))
        ++ndetection;
    for (const seq_scan_t& seq : ref.seq_scans_v)
      if (write_contig(os, seq, queries_v[seq.qix], ref, model_fw, model_rc, canonical, opts.tail_prob)) ++ndetection;
    return ndetection;
  }

} // namespace

query_scan_t::query_scan_t(const LLH<double>& llh, uint64_t nbins, bool canonical, uint64_t enmers)
  : fw(llh, nbins)
  , enmers(enmers)
{
  if (!canonical) rc.emplace(llh, nbins);
}

void query_scan_t::finalize()
{
  d_fw = fw.finalize();
  if (rc) d_rc = rc->finalize();
}

void bmodel_t::fit(vec<double> finite_v, double d_floor, double d_ceiling, size_t min_above)
{
  ok = false;
  shape = nanx();
  scale = nanx();
  p0 = 0.0;
  p1 = 0.0;
  this->d_floor = d_floor;
  this->d_ceiling = d_ceiling;
  nabove = 0;
  const size_t n = finite_v.size();

  gamma_cfg_t cfg;
  if (!fit_gamma_ml(finite_v, cfg, min_above, d_floor, d_ceiling)) return;
  if (!(cfg.shape > 0.0) || !(cfg.scale > 0.0)) return;
  shape = cfg.shape;
  scale = cfg.scale;
  p0 = cfg.p0;
  p1 = cfg.p1;
  this->d_floor = cfg.d_floor;
  this->d_ceiling = cfg.d_ceiling;
  const uint64_t nboundary = static_cast<uint64_t>(std::llround((cfg.p0 + cfg.p1) * static_cast<double>(n)));
  nabove = static_cast<uint64_t>(n) > nboundary ? static_cast<uint64_t>(n) - nboundary : 0;

  if (nmiss > 0) {
    const double total = static_cast<double>(nfinite) + static_cast<double>(nmiss);
    const double finite_fraction = static_cast<double>(nfinite) / total;
    p0 *= finite_fraction;
    p1 = (p1 * finite_fraction) + (static_cast<double>(nmiss) / total);
  }
  ok = true;
}

double bmodel_t::tail(bool high, double d) const
{
  if (!ok || !std::isfinite(d)) return nanx();

  gamma_cfg_t cfg;
  cfg.shape = shape;
  cfg.scale = scale;
  cfg.p0 = p0;
  cfg.p1 = p1;
  cfg.d_floor = d_floor;
  cfg.d_ceiling = d_ceiling;
  return high ? gamma_tail_high(cfg, d) : gamma_tail_low(cfg, d);
}

query_scan_t
scan_query(const Sketch& sketch, const LLH<double>& llh, const char* seq, uint64_t enmers, const detect_opts& opts)
{
  const uint64_t nbins = ceil_bins(enmers, opts.bin_shift);
  query_scan_t scan(llh, nbins, sketch.is_canonical(), enmers);
  const auto ctx = make_scan_ctx(sketch, opts.bin_shift, opts.hdist_th);
  if (sketch.is_canonical()) {
    scan_mers_range<true>(ctx, seq, 0, enmers, scan_agg_t{scan.fw, nullptr});
  } else {
    scan_mers_range<false>(ctx, seq, 0, enmers, scan_agg_t{scan.fw, &*scan.rc});
  }
  scan.finalize();
  return scan;
}

query_scan_t scan_query_packed(const Sketch& sketch, const LLH<double>& llh, const packed_seq_t& p, const detect_opts& opts)
{
  const uint64_t nbins = ceil_bins(p.enmers, opts.bin_shift);
  query_scan_t scan(llh, nbins, sketch.is_canonical(), p.enmers);
  const auto ctx = make_scan_ctx(sketch, opts.bin_shift, opts.hdist_th);
  const bool canonical = sketch.is_canonical();

  for (const uint32_t bin : p.skip_bins) {
    scan.fw.skip_mer(bin);
    if (!canonical) scan.rc->skip_mer(bin);
  }

  constexpr uint64_t block_starts = uint64_t(1) << 16;
  vec<char> buf(block_starts + ctx.k - 1);
  for (uint64_t j0 = 0; j0 < p.enmers; j0 += block_starts) {
    const uint64_t j1 = std::min(j0 + block_starts, p.enmers);
    const uint64_t nbase = (j1 - j0) + ctx.k - 1;
    decode_range(p, j0, nbase, buf.data());
    scan_agg_t agg{scan.fw, canonical ? nullptr : &*scan.rc, j0 >> opts.bin_shift};
    if (canonical) {
      scan_mers_range<true>(ctx, buf.data(), 0, j1 - j0, agg);
    } else {
      scan_mers_range<false>(ctx, buf.data(), 0, j1 - j0, agg);
    }
  }
  scan.finalize();
  return scan;
}

vec<probe_t> make_thresholds(const detect_opts& opts, double d_floor, double d_ceiling, double d_fw, double d_rc)
{
  vec<probe_t> thresholds_v;
  const bool fw_valid = is_valid_distance(d_fw);
  const bool rc_valid = is_valid_distance(d_rc);
  const bool high_fw = !fw_valid || !rc_valid || d_fw <= d_rc;
  const bool high_rc = !fw_valid || !rc_valid || d_rc <= d_fw;

  if (!opts.thresholds_v.empty()) {
    const auto place = [&](double d_seq, bool rc, bool allow_high) {
      if (!is_valid_distance(d_seq)) return;
      for (const double value : opts.thresholds_v) {
        const bool exact = value == 0.0;
        const double distance = exact ? d_floor + exact_match_epsilon : value;
        if (!is_valid_distance(distance) || (distance == d_seq && !exact)) continue;
        const side s = exact ? side::low : (is_high_side(distance, d_seq) ? side::high : side::low);
        if (!allow_high && s == side::high) continue;
        thresholds_v.push_back({distance, rc, s, exact});
      }
    };
    place(d_fw, false, high_fw);
    place(d_rc, true, high_rc);
    return thresholds_v;
  }

  const vec<double> fractions_v = grid_fractions(opts.nprobes, opts.probe_stretch);
  append_automatic(thresholds_v, d_floor, d_fw, false, side::low, fractions_v);
  if (high_fw) append_automatic(thresholds_v, d_ceiling, d_fw, false, side::high, fractions_v);
  append_automatic(thresholds_v, d_floor, d_rc, true, side::low, fractions_v);
  if (high_rc) append_automatic(thresholds_v, d_ceiling, d_rc, true, side::high, fractions_v);
  return thresholds_v;
}

vec<detection_t>
detect_intervals(query_scan_t& scan, const LLH<double>& llh, const detect_opts& opts, const vec<probe_t>& thresholds_v)
{
  vec<detection_t> detections_v;
  const uint64_t callable = callable_starts(scan.fw, scan.enmers, opts.bin_shift);
  const uint64_t tau_eff = ceil_bins(opts.tau, opts.bin_shift);

  IntExt<double>* ext[2] = {&scan.fw, scan.rc ? &*scan.rc : nullptr};
  const double d_seq[2] = {scan.d_fw, scan.d_rc};
  vec<interval_t> selected_low[2];
  vec<interval_t> selected_high[2];
  uint64_t selected_starts[2] = {0, 0};

  for (const side s : {side::low, side::high}) {
    const size_t side_ix = static_cast<size_t>(s);
    vec<const probe_t*> probes_v;
    for (const probe_t& thr : thresholds_v)
      if (thr.side == s) probes_v.push_back(&thr);

    std::sort(probes_v.begin(), probes_v.end(), [&](const probe_t* a, const probe_t* b) {
      if (a->distance != b->distance) return s == side::low ? a->distance < b->distance : a->distance > b->distance;
      return a->rc < b->rc;
    });

    for (const probe_t* thr : probes_v) {
      const size_t si = thr->rc ? 1 : 0;
      IntExt<double>* lane = ext[si];
      if (!lane || !is_valid_distance(d_seq[si])) continue;

      vec<interval_t>& selected_v = s == side::low ? selected_low[si] : selected_high[si];
      vec<interval_t> free_v;
      const vec<interval_t> whole_v{{0, lane->get_nbins()}};
      const vec<interval_t>* ranges_v = &whole_v;
      if (!opts.independent_levels) {
        free_v = free_ranges(selected_v, whole_v[0], tau_eff);
        if (free_v.empty()) continue;
        ranges_v = &free_v;
      }

      const vec<interval_t> merged_v = intervals_at(*lane, *thr, d_seq[si], *ranges_v, tau_eff, opts.chisq);
      if (merged_v.empty()) continue;

      vec<interval_t> bins_v;
      vec<interval_t> core_v;
      for (const interval_t& bins : merged_v) {
        const interval_t core_bins = opts.core ? lane->core(bins, 0) : bins;
        if (opts.core && std::find(core_v.begin(), core_v.end(), core_bins) != core_v.end()) continue;
        bins_v.push_back(bins);
        core_v.push_back(core_bins);
      }

      uint64_t batch_starts = 0;
      for (const interval_t& core_bins : core_v)
        batch_starts += starts_in(core_bins, opts.bin_shift, scan.enmers);
      selected_starts[side_ix] += batch_starts;

      for (size_t bi = 0; bi < core_v.size(); ++bi) {
        const interval_t core_bins = core_v[bi];
        const counts_t counts = lane->counts(core_bins);
        const double d = counts.v == 0 ? nanx() : llh.mle(counts.hist.data(), counts.u);
        detection_t di;
        di.bins = bins_v[bi];
        di.core = core_bins;
        di.side = s;
        di.rc = thr->rc;
        di.distance = thr->distance;
        di.d = d;
        di.d_seq = d_seq[si];
        detections_v.push_back(di);
        if (!opts.independent_levels) selected_v.push_back(core_bins);
      }
      if (!opts.independent_levels)
        std::sort(selected_v.begin(), selected_v.end(), [](interval_t a, interval_t b) { return a.a < b.a; });
      // Fixed safety stop; not a selection budget. Counts can overlap across strands here.
      if (static_cast<double>(selected_starts[side_ix]) > 0.5 * static_cast<double>(callable)) break;
    }
  }
  return detections_v;
}

void DetectSC::detect()
{
  const Container file(sketch_path);
  if (file.size() == 0) {
    error_exit("Reference container has no sketches: " + sketch_path.string());
  }

  const bool canonical = file.get_config().canonical;
  const uint32_t k = file.get_config().k;
  const uint64_t tau_bins = tau_in_bins(params.tau, params.bin_shift);
  const uint64_t tau_eff = tau_bins >> params.bin_shift;
  const uint64_t step_bins = std::max<uint64_t>(1, tau_eff / 2);
  const bool ascii_query = std::getenv("GDIF_ASCII_QUERY") != nullptr;

  // Read and pack the query once. The packed form is read-only for the rest of the run.
  std::mt19937 phase_rng(seed);
  std::uniform_int_distribution<uint64_t> phase_pick(0, step_bins - 1);
  vec<packed_seq_t> packed_v;
  vec<query_info_t> queries_v;
  vec<uint64_t> phases_v;
  vec<std::pair<str, str>> skipped_v;
  uint64_t nskip = 0;
  {
    QSeq qs(query_path);
    bool is_contd = true;
    while (is_contd) {
      qs.clear();
      is_contd = qs.read_next_batch();
      for (const qseq_t& query : qs.get_batch_v()) {
        const query_enmers_t enmers = query_enmers(query, k, params, tau_eff);
        if (!enmers.enmers) {
          ++nskip;
          skipped_v.push_back({query.qid, enmers.reason});
          continue;
        }
        packed_seq_t packed;
        pack_sequence(query.seq.data(), query.seq.size(), packed);
        packed.enmers = *enmers.enmers;
        build_skip_bins(packed, k, params.bin_shift);
        packed_v.push_back(std::move(packed));
        queries_v.push_back({query.qid, query.seq.size(), *enmers.enmers});
        phases_v.push_back(phase_pick(phase_rng));
      }
    }
  }

  ThreadPool pool(std::max(1u, num_threads));

  const uint64_t ncontigs = packed_v.size();
  const uint64_t wave_refs = ncontigs == 0 ? 1 : std::max<uint64_t>(1, (uint64_t(pool.size()) + ncontigs - 1) / ncontigs);
  const uint32_t batch_size = static_cast<uint32_t>(std::min<uint64_t>(wave_refs, file.size()));

  info_msg("Detecting ",
           query_path,
           " against ",
           file.size(),
           " sketch(es) with ",
           pool.size(),
           " thread(s), reference batch ",
           batch_size);
  open_output(output_file, output_path, output_stream);
  std::ostream& os = *output_stream;
  set_output_precision(os);
  write_provenance(os);
  write_header(os, canonical);
  for (const auto& [qid, reason] : skipped_v) {
    meta_row meta(os, "skipped", "-");
    meta.value(qid).value(reason);
  }

  uint64_t ndetection = 0;
  for (uint32_t r0 = 0; r0 < file.size(); r0 += batch_size) {
    const uint32_t r1 = std::min<uint32_t>(file.size(), r0 + batch_size);
    const uint32_t batch_n = r1 - r0;

    vec<reference_t> refs_v;
    refs_v.reserve(batch_n);
    for (uint32_t ri = r0; ri < r1; ++ri) {
      refs_v.push_back(load_reference(file, ri, params, tau_bins));
      warn_unreachable_thresholds(refs_v.back(), params);
    }

    vec<contig_result_t> results_v(uint64_t(batch_n) * ncontigs);
    pool.parallel_for(results_v.size(), 1, [&](uint64_t task) {
      const uint64_t r = task / ncontigs;
      const uint64_t qix = task % ncontigs;
      reference_t& ref = refs_v[r];
      const packed_seq_t& p = packed_v[qix];

      query_scan_t scan = [&]() {
        if (ascii_query) {
          vec<char> ascii(p.len);
          decode_range(p, 0, p.len, ascii.data());
          return scan_query(ref.sketch, ref.llh, ascii.data(), p.enmers, params);
        }
        return scan_query_packed(ref.sketch, ref.llh, p, params);
      }();

      contig_result_t& result = results_v[task];
      const uint64_t max_end_bin = p.enmers >> params.bin_shift;
      const vec<uint64_t> bins_v = sample_windows(scan.fw, max_end_bin, tau_eff, step_bins, phases_v[qix]);
      record_values(result.fw, scan.rc ? &result.rc : nullptr, ref.llh, scan, bins_v, tau_eff);

      const vec<probe_t> thresholds_v = make_thresholds(params, ref.d_floor, ref.d_ceiling, scan.d_fw, scan.d_rc);
      const double strand_diff = scan.rc ? ::strand_diff(scan.d_fw, scan.d_rc) : nanx();
      for (detection_t di : detect_intervals(scan, ref.llh, params, thresholds_v)) {
        di.qix = qix;
        di.strand = scan.rc ? report_strand(di.rc, strand_diff) : '.';
        result.detections_v.push_back(di);
      }
      result.seq = {qix, scan.d_fw, scan.d_rc};
    });

    for (uint32_t r = 0; r < batch_n; ++r) {
      reference_t& ref = refs_v[r];
      for (uint64_t qix = 0; qix < ncontigs; ++qix) {
        const contig_result_t& result = results_v[uint64_t(r) * ncontigs + qix];
        ref.values_fw.merge(result.fw);
        if (!canonical) ref.values_rc.merge(result.rc);
        ref.detections_v.insert(ref.detections_v.end(), result.detections_v.begin(), result.detections_v.end());
        ref.seq_scans_v.push_back(result.seq);
      }
      ndetection += write_reference(os, ref, queries_v, canonical, k, params);

      const scentry& e = file.get_entry(r0 + r);
      file.advise(e.buckets_offset, e.buckets_len, MADV_DONTNEED);
    }
  }

  if (nskip > 0) info_msg("Skipped ", nskip, " query sequence(s) unsuitable for -l ", params.tau);
  info_msg("Reported ", ndetection, " interval(s)");
}

bool DetectSC::validate_configuration()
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
  require(
    params.nprobes >= 1 && params.nprobes <= max_probes, "--probes must be in [1, ", max_probes, "]; got ", params.nprobes);
  const double max_stretch = max_probe_stretch(params.nprobes);
  require(params.probe_stretch >= 1.0 && params.probe_stretch < max_stretch,
          "--probe-stretch must be in [1, ",
          max_stretch,
          "); got ",
          params.probe_stretch);
  if (!params.thresholds_v.empty()) {
    require(std::all_of(params.thresholds_v.begin(),
                        params.thresholds_v.end(),
                        [](double t) { return t == 0.0 || (t > LB && t < UB); }),
            "--thresholds must be 0 or in (",
            LB,
            ", ",
            UB,
            ")");
    vec<double> ordered_v = params.thresholds_v;
    std::sort(ordered_v.begin(), ordered_v.end());
    require(std::adjacent_find(ordered_v.begin(), ordered_v.end()) == ordered_v.end(), "--thresholds values must be unique");
  }
  require(params.tail_prob > 0.0 && params.tail_prob <= 1.0, "--tail-prob must be in (0, 1]; got ", params.tail_prob);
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

DetectSC::DetectSC(CLI::App& sc)
{
  sc.validate_optional_arguments();
  sc.add_option("query-path", query_path, "Query FASTA/FASTQ file <path> or URL (gzip compatible)")
    ->required()
    ->check(url_validator | CLI::ExistingFile);
  sc.add_option("sketch-path", sketch_path, "Reference sketch <path>")->required()->check(CLI::ExistingFile);
  sc.add_option("-l", params.tau, "Window and minimum interval length in k-mers, rounded to whole bins")
    ->required()
    ->check(CLI::PositiveNumber);
  sc.add_option("-b,--bin-shift",
                params.bin_shift,
                "Bin width as pow(2, b); higher is faster and uses less memory but approximates coordinates [3]");
  sc.add_option("--hdist-th", params.hdist_th, "Maximum Hamming distance for a k-mer to match [3]");
  sc.add_option("--probes", params.nprobes, "Automatic thresholds per side; lower is faster [4]")
    ->check(CLI::Range(1, static_cast<int>(max_probes)));
  sc.add_option("--probe-stretch", params.probe_stretch, "Stretch automatic threshold gaps; 1 = base grid [1.25]")
    ->check(CLI::PositiveNumber);
  sc.add_option("--thresholds", params.thresholds_v, "Explicit distance thresholds; 0 = exact matches, skips automatic grid")
    ->expected(1, 64)
    ->check(CLI::Number);
  sc.add_option("--tail-prob", params.tail_prob, "Tail probability cutoff; 1 disables [0.05]");
  sc.add_flag("--independent-levels",
              params.independent_levels,
              "Enumerate every threshold independently instead of filling gaps [off]");
  sc.add_option("--sample-size", params.sample_size, "Maximum distances used for the tail fit [1000]")
    ->check(CLI::NonNegativeNumber);
  sc.add_option("--chisq", params.chisq, "Chi-square threshold for merging overlapping intervals [33.00051]")
    ->check(CLI::NonNegativeNumber);
  sc.add_flag("--core", params.core, "Collapse intervals onto their cores, without flanking regions [off]");
  sc.add_option("-o,--output,--output-path", output_path, "Write output to a file at <path> (use - for stdout) [stdout]");
  sc.callback([&]() {
    if (!validate_configuration()) exit_failure();
  });
}
