#include "detect.hpp"

#include "bgamma.hpp"
#include "msg.hpp"
#include "random.hpp"
#include "rqseq.hpp"
#include "scan.hpp"
#include "utils.hpp"
#include "windows.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <random>
#include <utility>

#include <boost/math/distributions/gamma.hpp>

namespace {

  constexpr size_t min_fit_windows = 50;
  constexpr size_t warn_fit_windows = 100;
  constexpr uint64_t sample_size_reqf = 10;
  constexpr uint64_t min_sample_size = 100;

  struct scan_agg_t
  {
    IntExt<double>& fw;
    IntExt<double>* rc;

    void operator()(uint64_t bin, uint32_t hd, bool is_rc) const { (is_rc ? *rc : fw).aggregate_mer(hd, bin); }
    void skip_mer(uint64_t bin) const
    {
      fw.skip_mer(bin);
      if (rc) rc->skip_mer(bin);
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

  vec<interval_t> start_ranges(const vec<interval_t>& bins_v, uint64_t bin_shift, uint64_t enmers)
  {
    vec<interval_t> ranges_v;
    ranges_v.reserve(bins_v.size());
    for (const interval_t& bins : bins_v) {
      const uint64_t left = bins.a << bin_shift;
      const uint64_t right = std::min(bins.b << bin_shift, enmers);
      if (left < right) ranges_v.push_back({left, right});
    }
    return ranges_v;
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

  class Selection
  {
  public:
    explicit Selection(uint64_t n_callable)
      : n_callable(n_callable)
    {
    }

    bool add_if_fits(const vec<interval_t>& bins_v, uint64_t bin_shift, uint64_t enmers, double max_fraction)
    {
      const vec<interval_t> extra_v = start_ranges(bins_v, bin_shift, enmers);
      if (extra_v.empty()) return true;

      vec<interval_t> merged_v = ranges_v;
      const size_t split = merged_v.size();
      merged_v.insert(merged_v.end(), extra_v.begin(), extra_v.end());
      const auto by_start = [](interval_t a, interval_t b) { return a.a < b.a; };
      std::inplace_merge(merged_v.begin(), merged_v.begin() + static_cast<std::ptrdiff_t>(split), merged_v.end(), by_start);

      uint64_t covered = 0;
      size_t keep = 0;
      interval_t current = merged_v[0];
      for (size_t i = 1; i < merged_v.size(); ++i) {
        if (merged_v[i].a <= current.b) {
          current.b = std::max(current.b, merged_v[i].b);
        } else {
          covered += current.b - current.a;
          merged_v[keep++] = current;
          current = merged_v[i];
        }
      }
      covered += current.b - current.a;
      merged_v[keep++] = current;

      if (static_cast<double>(covered) > max_fraction * static_cast<double>(n_callable)) return false;
      merged_v.resize(keep);
      ranges_v = std::move(merged_v);
      n_covered = covered;
      return true;
    }

    [[nodiscard]] double fraction() const
    {
      return n_callable == 0 ? 0.0 : static_cast<double>(n_covered) / static_cast<double>(n_callable);
    }

  private:
    uint64_t n_callable;
    vec<interval_t> ranges_v;
    uint64_t n_covered = 0;
  };

  struct window_values_t
  {
    vec<float> d_v;
    uint64_t n_empty = 0;
    uint64_t n_miss = 0;
    uint64_t n_invalid = 0;

    void add(const counts_t& counts, const LLH<double>& llh)
    {
      if (counts.v == 0) {
        if (counts.u == 0)
          ++n_empty;
        else
          ++n_miss;
        return;
      }
      const double d = llh.mle(counts.hist.data(), counts.u);
      if (!is_valid_distance(d)) {
        ++n_invalid;
        return;
      }
      d_v.push_back(static_cast<float>(d));
    }

    [[nodiscard]] tail_t fit(const LLH<double>& llh, double d_floor, uint64_t sample_size) const
    {
      const size_t n = std::min<size_t>(sample_size, d_v.size());
      vec<float> picked_v(n);
      std::mt19937 rng(seed);
      std::sample(d_v.begin(), d_v.end(), picked_v.begin(), n, rng);
      vec<double> sample_v;
      sample_v.reserve(n);
      for (const float d : picked_v)
        sample_v.push_back(d);

      tail_t model;
      model.n = d_v.size() + n_empty + n_miss + n_invalid;
      model.n_finite = d_v.size();
      model.n_miss = n_miss;
      model.n_empty = n_empty;
      model.n_invalid = n_invalid;
      const size_t min_above = std::max<size_t>(min_fit_windows, sample_v.size() / sample_size_reqf);
      model.fit(std::move(sample_v), d_floor, min_above);
      return model;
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
    ext.bind(thr.distance, d_seq);
    for (const interval_t& range : ranges_v)
      ext.extract_intervals(tau_eff, range);
    ext.merge_intervals(chisq);
    return ext.get_intervals_v();
  }

  vec<double> grid_fractions(uint32_t nprobes)
  {
    const uint32_t r = std::max(nprobes, 4u);
    const double denominator = static_cast<double>((uint64_t{1} << (r + 1)) - 1);
    vec<double> fractions_v;
    fractions_v.reserve(nprobes);
    for (uint32_t k = 1; k <= nprobes; ++k)
      fractions_v.push_back(static_cast<double>((uint64_t{1} << k) - 1) / denominator);
    return fractions_v;
  }

  void
  append_automatic(vec<probe_t>& thresholds_v, double anchor, double d_seq, bool rc, side s, const vec<double>& fractions_v)
  {
    if (!is_valid_distance(anchor) || !is_valid_distance(d_seq)) return;
    if (s == side::high ? !(anchor > d_seq) : !(anchor < d_seq)) return;

    bool have_last = false;
    double last = nanx();
    for (const double fraction : fractions_v) {
      const double distance = anchor + ((d_seq - anchor) * fraction);
      if (!is_valid_distance(distance)) continue;
      if (s == side::high ? !(distance > d_seq) : !(distance < d_seq)) continue;
      if (have_last && distance == last) continue;
      thresholds_v.push_back({distance, rc, s});
      last = distance;
      have_last = true;
    }
  }

  const char* side_name(side s) { return s == side::low ? "low" : "high"; }

  // Detections are buffered until the window models are fitted, so each row refers back to the
  // query identity it was produced from.
  struct query_info_t
  {
    str qid;
    uint64_t len = 0;
    uint64_t enmers = 0;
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
  };

  std::optional<uint64_t> query_enmers(const qseq_t& query, uint32_t k, const detect_opts& opts, uint64_t tau_eff)
  {
    const uint64_t length = query.seq.size();
    if (length < k) {
      warn_msg("query ", query.qid, ": skipped, shorter than the k-mer length (len=", length, ", k=", k, ")");
      return std::nullopt;
    }
    const uint64_t enmers = length - k + 1;
    const uint64_t nbins = ceil_bins(enmers, opts.bin_shift);
    if (nbins < 2) {
      warn_msg("query ",
               query.qid,
               ": skipped, fewer than two bins (len=",
               length,
               ", bin size=",
               uint64_t(1) << opts.bin_shift,
               ")");
      return std::nullopt;
    }
    if (tau_eff > nbins) {
      warn_msg("query ", query.qid, ": skipped, -l exceeds the query; no interval of that length fits");
      return std::nullopt;
    }
    return enmers;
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
    row("seq")("seq_len")("start")("end");
    if (!canonical) row("strand")("is_rc");
    row("reference")("threshold")("side")("d")("d_seq")("selected_fraction")("tail");
    os << '\n';
  }

  void write_anchor(std::ostream& os, const reference_t& ref)
  {
    os << "# anchors\t" << ref.sketch.get_rname() << '\t';
    if (std::isfinite(ref.d_floor))
      os << ref.d_floor;
    else
      os << "NA";
    os << '\t';
    if (std::isfinite(ref.d_ceiling))
      os << ref.d_ceiling;
    else
      os << "NA";
    os << '\n';
  }

  void warn_tail(const str& rname, const tail_t& model, bool needed)
  {
    const auto emit = [&](const str& why) {
      if (needed)
        warn_msg(why);
      else
        verbose_msg(why);
    };
    if (!model.ok) {
      emit(concat_msg(
        "[", rname, "] tail fit rejected: ", model.n_finite, " finite windows, ", model.n_miss, " without hits; tail is NA"));
      return;
    }
    if (model.n_above < warn_fit_windows)
      emit(concat_msg("[",
                      rname,
                      "] tail fit rests on only ",
                      model.n_above,
                      " windows above the floor; tail is unstable (raise --sample-size)"));
  }

  void warn_unreachable_thresholds(const vec<reference_t>& refs_v, const detect_opts& opts)
  {
    if (opts.thresholds_v.empty()) return;
    for (const reference_t& ref : refs_v) {
      for (const double distance : opts.thresholds_v) {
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
  }

  void record_values(reference_t& ref, const query_scan_t& scan, const vec<uint64_t>& bins_v, uint64_t tau_eff)
  {
    for (const uint64_t bin : bins_v) {
      const interval_t bins{bin, bin + tau_eff};
      ref.values_fw.add(scan.fw.counts(bins), ref.llh);
      if (scan.rc) ref.values_rc.add(scan.rc->counts(bins), ref.llh);
    }
  }

  vec<reference_t> load_references(const Container& file, const detect_opts& opts, uint64_t tau)
  {
    vec<reference_t> refs_v;
    refs_v.reserve(file.size());
    for (uint32_t i = 0; i < file.size(); ++i) {
      Sketch sketch = file.open(i, SketchLoad::Buckets);
      LLH<double> llh = make_llhf(sketch, opts.hdist_th, sketch.get_spurious_f(opts.hdist_th));
      const double d_floor = min_estimable_distance(llh, tau);
      const double d_ceiling = max_estimable_distance(llh, tau);
      refs_v.push_back(reference_t{std::move(sketch), std::move(llh), d_floor, d_ceiling, {}, {}, {}});
    }
    return refs_v;
  }

  void write_detection(std::ostream& os,
                       const detection_t& di,
                       const query_info_t& query,
                       const reference_t& ref,
                       const tail_t& model_fw,
                       const tail_t& model_rc,
                       bool canonical,
                       uint32_t k,
                       uint64_t bin_shift)
  {
    const interval_t coords = bins_to_coord(di.bins, bin_shift, query.enmers, k);
    tsv_row row(os);
    row(query.qid)(query.len)(coords.a)(coords.b);
    if (!canonical) row(di.strand)(static_cast<uint32_t>(di.rc));
    row(ref.sketch.get_rname())(di.distance)(side_name(di.side));
    put_num(row, di.d);
    put_num(row, di.d_seq);
    row(di.selected_fraction);
    const tail_t& model = di.rc ? model_rc : model_fw;
    const double tail = is_valid_distance(di.d) ? model.tail(di.side == side::high, di.d) : nanx();
    put_num(row, tail);
    os << '\n';
  }

  void write_report(std::ostream& os,
                    const vec<reference_t>& refs_v,
                    const vec<query_info_t>& queries_v,
                    bool canonical,
                    uint32_t k,
                    const detect_opts& opts)
  {
    for (const reference_t& ref : refs_v) {
      const tail_t model_fw = ref.values_fw.fit(ref.llh, ref.d_floor, opts.sample_size);
      const tail_t model_rc = canonical ? tail_t{} : ref.values_rc.fit(ref.llh, ref.d_floor, opts.sample_size);
      write_anchor(os, ref);
      warn_tail(ref.sketch.get_rname(), model_fw, needs_tail(ref.detections_v, false));
      if (!canonical) warn_tail(ref.sketch.get_rname(), model_rc, needs_tail(ref.detections_v, true));

      for (const detection_t& di : ref.detections_v)
        write_detection(os, di, queries_v[di.qix], ref, model_fw, model_rc, canonical, k, opts.bin_shift);
    }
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

void tail_t::fit(vec<double> finite_v, double d_floor, size_t min_above)
{
  ok = false;
  shape = nanx();
  scale = nanx();
  p0 = 0.0;
  this->d_floor = d_floor;
  n_above = 0;
  const size_t n = finite_v.size();

  gamma_cfg_t cfg;
  if (!fit_gamma_ml(std::move(finite_v), cfg, min_above, d_floor)) return;
  if (!(cfg.shape > 0.0) || !(cfg.scale > 0.0)) return;
  shape = cfg.shape;
  scale = cfg.scale;
  p0 = cfg.p0;
  d_floor = cfg.d_floor;
  n_above = n - static_cast<uint64_t>(std::llround(cfg.p0 * static_cast<double>(n)));
  ok = true;
}

double tail_t::tail(bool high, double d) const
{
  if (!ok || !std::isfinite(d)) return nanx();
  const double tol = 1e-12 * std::max(1.0, std::abs(d_floor));
  const bool above = d > d_floor + tol;
  if (!high) {
    if (d < d_floor - tol) return 0.0;
    if (!above) return p0;
  } else if (!above) {
    return 1.0;
  }
  if (!(shape > 0.0) || !(scale > 0.0)) return nanx();

  try {
    const boost::math::gamma_distribution<double> gamma(shape, scale);
    if (!high) return p0 + ((1.0 - p0) * boost::math::cdf(gamma, d));
    return (1.0 - p0) * boost::math::cdf(boost::math::complement(gamma, d));
  } catch (const std::exception&) {
    return nanx();
  }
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

vec<probe_t> make_thresholds(const detect_opts& opts, double d_floor, double d_ceiling, double d_fw, double d_rc)
{
  vec<probe_t> thresholds_v;
  if (!opts.thresholds_v.empty()) {
    const auto place = [&](double d_seq, bool rc) {
      if (!is_valid_distance(d_seq)) return;
      for (const double distance : opts.thresholds_v) {
        if (!is_valid_distance(distance) || distance == d_seq) continue;
        thresholds_v.push_back({distance, rc, is_high_side(distance, d_seq) ? side::high : side::low});
      }
    };
    place(d_fw, false);
    place(d_rc, true);
    return thresholds_v;
  }

  const vec<double> fractions_v = grid_fractions(opts.nprobes);
  append_automatic(thresholds_v, d_floor, d_fw, false, side::low, fractions_v);
  append_automatic(thresholds_v, d_ceiling, d_fw, false, side::high, fractions_v);
  append_automatic(thresholds_v, d_floor, d_rc, true, side::low, fractions_v);
  append_automatic(thresholds_v, d_ceiling, d_rc, true, side::high, fractions_v);
  return thresholds_v;
}

vec<detection_t>
detect_intervals(query_scan_t& scan, const LLH<double>& llh, const detect_opts& opts, const vec<probe_t>& thresholds_v)
{
  vec<detection_t> detections_v;
  const uint64_t callable = callable_starts(scan.fw, scan.enmers, opts.bin_shift);
  const uint64_t tau_eff = ceil_bins(opts.tau, opts.bin_shift);
  const double max_fraction = opts.thresholds_v.empty() ? opts.max_p : 1.0;

  IntExt<double>* ext[2] = {&scan.fw, scan.rc ? &*scan.rc : nullptr};
  const double d_seq[2] = {scan.d_fw, scan.d_rc};
  vec<interval_t> selected_low[2];
  vec<interval_t> selected_high[2];

  Selection low_side(callable);
  Selection high_side(callable);

  for (const side s : {side::low, side::high}) {
    vec<const probe_t*> probes_v;
    for (const probe_t& thr : thresholds_v)
      if (thr.side == s) probes_v.push_back(&thr);

    std::sort(probes_v.begin(), probes_v.end(), [&](const probe_t* a, const probe_t* b) {
      if (a->distance != b->distance) return s == side::low ? a->distance < b->distance : a->distance > b->distance;
      return a->rc < b->rc;
    });

    Selection& side_selection = s == side::low ? low_side : high_side;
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

      const vec<interval_t> batch_v = intervals_at(*lane, *thr, d_seq[si], *ranges_v, tau_eff, opts.chisq);
      if (batch_v.empty()) continue;
      if (!side_selection.add_if_fits(batch_v, opts.bin_shift, scan.enmers, max_fraction)) continue;

      const double fraction = side_selection.fraction();
      for (const interval_t& bins : batch_v) {
        const counts_t counts = lane->counts(bins);
        const double d = counts.v == 0 ? nanx() : llh.mle(counts.hist.data(), counts.u);
        detection_t di;
        di.bins = bins;
        di.side = s;
        di.rc = thr->rc;
        di.distance = thr->distance;
        di.d = d;
        di.d_seq = d_seq[si];
        di.selected_fraction = fraction;
        detections_v.push_back(di);
        if (!opts.independent_levels) selected_v.push_back(bins);
      }
      if (!opts.independent_levels)
        std::sort(selected_v.begin(), selected_v.end(), [](interval_t a, interval_t b) { return a.a < b.a; });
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
  const uint64_t tau_bins = tau_in_bins(params.tau, params.bin_shift);
  const uint64_t tau_eff = tau_bins >> params.bin_shift;
  const uint64_t step_bins = std::max<uint64_t>(1, tau_eff / 2);
  std::mt19937 phase_rng(seed);
  std::uniform_int_distribution<uint64_t> phase_pick(0, step_bins - 1);
  vec<reference_t> refs_v = load_references(file, params, tau_bins);
  const uint32_t k = refs_v.front().sketch.get_k();

  vec<query_info_t> queries_v;
  info_msg("Detecting ", query_path, " against ", refs_v.size(), " sketch(es)");
  uint64_t ndetection = 0;
  uint64_t nskip = 0;

  warn_unreachable_thresholds(refs_v, params);

  open_output(output_file, output_path, output_stream);
  std::ostream& os = *output_stream;
  set_precision(os, 5);
  write_provenance(os);
  write_header(os, canonical);

  QSeq qs(query_path);
  bool is_contd = true;
  while (is_contd) {
    qs.clear();
    is_contd = qs.read_next_batch();
    for (const qseq_t& query : qs.get_batch_v()) {
      const std::optional<uint64_t> enmers = query_enmers(query, k, params, tau_eff);
      if (!enmers) {
        ++nskip;
        continue;
      }
      const size_t qix = queries_v.size();
      queries_v.push_back({query.qid, query.seq.size(), *enmers});

      const uint64_t phase = phase_pick(phase_rng);
      const uint64_t max_end_bin = *enmers >> params.bin_shift;
      vec<uint64_t> bins_v;
      bool sampled = false;
      for (reference_t& ref : refs_v) {
        query_scan_t scan = scan_query(ref.sketch, ref.llh, query.seq.data(), *enmers, params);
        if (!sampled) {
          bins_v = sample_windows(scan.fw, max_end_bin, tau_eff, step_bins, phase);
          sampled = true;
        }
        record_values(ref, scan, bins_v, tau_eff);

        const vec<probe_t> thresholds_v = make_thresholds(params, ref.d_floor, ref.d_ceiling, scan.d_fw, scan.d_rc);
        const double strand_diff = scan.rc ? ::strand_diff(scan.d_fw, scan.d_rc) : nanx();
        for (detection_t di : detect_intervals(scan, ref.llh, params, thresholds_v)) {
          di.qix = qix;
          di.strand = scan.rc ? report_strand(di.rc, strand_diff) : '.';
          ref.detections_v.push_back(di);
          ++ndetection;
        }
      }
    }
  }

  write_report(os, refs_v, queries_v, canonical, k, params);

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
  require(params.max_p > 0.0 && params.max_p <= 1.0, "--max-p must be in (0, 1]; got ", params.max_p);
  require(
    params.sample_size >= min_sample_size, "--sample-size must be at least ", min_sample_size, "; got ", params.sample_size);
  if (!params.thresholds_v.empty()) {
    require(std::all_of(params.thresholds_v.begin(), params.thresholds_v.end(), [](double t) { return t > LB && t < UB; }),
            "--thresholds must be in (",
            LB,
            ", ",
            UB,
            ")");
    vec<double> ordered_v = params.thresholds_v;
    std::sort(ordered_v.begin(), ordered_v.end());
    require(std::adjacent_find(ordered_v.begin(), ordered_v.end()) == ordered_v.end(), "--thresholds values must be unique");
  }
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
  sc.add_option("-l",
                params.tau,
                "Window and minimum interval length in k-mers. Rounds up to whole bins and must span at least two bins.")
    ->required()
    ->check(CLI::PositiveNumber);
  sc.add_option("-b,--bin-shift", params.bin_shift, "Bin width as a power of two in k-mers (0 = one k-mer per bin) [1]");
  sc.add_option("--hdist-th", params.hdist_th, "Maximum Hamming distance for a k-mer to match [3]");
  sc.add_option("--probes",
                params.nprobes,
                "Thresholds per side, nearest the anchor first. Values below four keep that many thresholds of the "
                "four-point grid; larger values add thresholds nearer the anchor [4]")
    ->check(CLI::Range(1, static_cast<int>(max_probes)));
  sc.add_option(
    "--max-p", params.max_p, "Maximum fraction of callable k-mer starts selected on one side of a contig [0.05]");
  sc.add_option("--thresholds", params.thresholds_v, "Exact distance thresholds. Skips the automatic grid and --max-p")
    ->expected(1, 64)
    ->check(CLI::Number);
  sc.add_flag("--independent-levels",
              params.independent_levels,
              "Let every threshold enumerate its own intervals, allowing overlapping calls. By default, thresholds "
              "select in order of extremity on each side and later thresholds fill only the free ranges [off]");
  sc.add_option("--sample-size", params.sample_size, "Maximum window distances used for the tail fit (at least 100) [1000]")
    ->check(CLI::NonNegativeNumber);
  sc.add_option("--chisq", params.chisq, "Chi-square threshold for merging overlapping intervals [33.00051]")
    ->check(CLI::NonNegativeNumber);
  sc.add_option("-o,--output,--output-path", output_path, "Write output to a file at <path> (use - for stdout) [stdout]");
  sc.callback([&]() {
    if (!validate_configuration()) exit_failure();
  });
}
