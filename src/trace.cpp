#include "trace.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

#include "distance.hpp"
#include "msg.hpp"
#include "random.hpp"
#include "windows.hpp"
#include "scan.hpp"
#include "utils.hpp"

namespace {

  constexpr size_t max_lanes = rwidth;
  constexpr uint32_t default_hdist_th = 3;

  uint64_t bins_for(uint64_t len, uint64_t bin_shift) { return (len + (uint64_t(1) << bin_shift) - 1) >> bin_shift; }

  cmlane_t make_lanes(const vec<double>& thresholds_v)
  {
    cmlane_t lanes{};
    lanes.fill(d_eps);
    for (size_t i = 0; i < thresholds_v.size(); ++i)
      lanes[i] = thresholds_v[i];
    return lanes;
  }

  struct trace_agg_t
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

  void put(tsv_row& row, double value)
  {
    if (std::isfinite(value)) {
      row(value);
    } else {
      row("NA");
    }
  }

} // namespace

bool TraceSC::validate_configuration()
{
  const bool is_valid = std::all_of(thresholds_v.begin(), thresholds_v.end(), [](double t) { return t > LB && t < UB; });
  if (!is_valid) error_msg("--thresholds must be in (", std::setprecision(8), LB, ", ", UB, ").");
  return is_valid;
}

void TraceSC::write_header(std::ostream& os, bool canonical) const
{
  tsv_row row(os);
  row("seq")("start")("end")("L");
  if (!canonical) row("strand")("C");
  row("reference")("skip")("n_valid");
  for (uint32_t x = 0; x <= hdist_th; ++x)
    row(concat_msg("h", x));
  row("n_miss")("d_seq")("d_roll");
  for (size_t lane = 1; lane <= thresholds_v.size(); ++lane)
    row(concat_msg("C", lane));
  for (size_t lane = 1; lane <= thresholds_v.size(); ++lane)
    row(concat_msg("S", lane));
  os << '\n';

  meta_row meta(os, "settings", "-");
  for (const double t : thresholds_v)
    meta.value(t);
}

void TraceSC::write_per_strand(const qseq_t& query,
                               const Sketch& sketch,
                               const LLH<cmlane_t>& llhf,
                               const strand_view_t& view,
                               uint64_t enmers,
                               ThreadPool& pool) const
{
  const IntExt<cmlane_t>& ext = view.ext;
  const uint64_t nbins = ext.get_nbins();
  const uint64_t tau_bin = bins_for(tau, bin_shift);
  const uint64_t before = (tau_bin - 1) / 2;
  const uint32_t k = sketch.get_k();

  vec<double> d_roll_v(nbins, nanx());
  pool.parallel_for(nbins, 64, [&](uint64_t i) {
    if (i < before) return;
    const uint64_t a = i - before;
    if (a + tau_bin > nbins) return;
    const counts_t c = ext.counts({a, a + tau_bin});
    d_roll_v[i] = llhf.mle(c.hist.data(), c.u);
  });

  const size_t nlanes = thresholds_v.size();
  const str& rname = sketch.get_rname();
  std::ostream& os = std::cout;
  for (uint64_t i = 0; i < nbins; ++i) {
    const counts_t c = ext.counts({i, i + 1});
    const interval_t bp = bins_to_coord({i, i + 1}, bin_shift, enmers, k);

    tsv_row row(os);
    row(query.qid)(bp.a)(bp.b)(query.seq.size());
    if (!sketch.is_canonical()) {
      row(view.is_rc ? '-' : '+');
      if (view.strand == '.')
        row("NA");
      else
        row(view.strand == '+' ? 1u : 0u);
    }
    row(rname)(static_cast<uint32_t>(ext.is_skip(i)))(c.v + c.u);
    for (uint32_t x = 0; x <= hdist_th; ++x)
      row(c.hist[x]);
    row(c.u);
    put(row, view.d_seq);
    put(row, d_roll_v[i]);
    for (size_t lane = 0; lane < nlanes; ++lane)
      put(row, ext.first_derivative_at(i + 1, lane));
    for (size_t lane = 0; lane < nlanes; ++lane)
      put(row, ext.second_derivative_at(i + 1, lane));
    os << '\n';
  }
}

void TraceSC::trace_sequence(const qseq_t& query, const Sketch& sketch, const LLH<cmlane_t>& llhf, ThreadPool& pool)
{
  using ext_t = IntExt<cmlane_t>;
  const uint32_t k = sketch.get_k();
  const uint64_t len = query.seq.size();
  if (len < k) {
    warn_msg("query ", query.qid, ": skipped, shorter than the k-mer length (len=", len, ", k=", k, ")");
    return;
  }

  const uint64_t enmers = len - k + 1;
  const uint64_t nbins = bins_for(enmers, bin_shift);
  const size_t nact = thresholds_v.size();
  const scan_ctx_t ctx = make_scan_ctx(sketch, bin_shift, hdist_th);
  ext_t fw(llhf, nbins, nact);
  std::optional<ext_t> rc;
  if (sketch.is_canonical()) {
    scan_mers_range<true>(ctx, query.seq.data(), 0, enmers, trace_agg_t{fw, nullptr});
  } else {
    rc.emplace(llhf, nbins, nact);
    scan_mers_range<false>(ctx, query.seq.data(), 0, enmers, trace_agg_t{fw, &*rc});
  }

  const double d_fw = fw.prepare();
  const double d_rc = rc ? rc->prepare() : nanx();
  const double d_diff = rc ? strand_diff(d_fw, d_rc) : nanx();

  write_per_strand(query, sketch, llhf, {fw, false, report_strand(false, d_diff), d_fw}, enmers, pool);
  if (rc) write_per_strand(query, sketch, llhf, {*rc, true, report_strand(true, d_diff), d_rc}, enmers, pool);
}

void TraceSC::trace()
{
  if (!check_input_type(query_path, input_type::sequence, "trace query-path (first positional)")) exit_failure();
  if (!check_input_type(sketch_path, input_type::container, "trace sketch-path (second positional)")) exit_failure();
  const Container file(sketch_path);
  if (file.size() == 0) error_exit("Container has no sketches: " + sketch_path.string());

  const sketch_config_t& cfg = file.get_config();
  hdist_th = std::min<uint32_t>(default_hdist_th, static_cast<uint32_t>(cfg.k - cfg.h));

  const uint64_t bin_size = uint64_t(1) << bin_shift;
  const uint64_t tau_bin = bins_for(tau, bin_shift);
  if (tau_bin * bin_size != tau)
    warn_msg("-l ", tau, " is rounded up to ", tau_bin * bin_size, " k-mers: windows span whole bins of ", bin_size);

  std::ostream& os = std::cout;
  set_output_precision(os);
  write_provenance(os);
  write_header(os, cfg.canonical);

  ThreadPool pool(std::max(1u, num_threads));
  info_msg("Tracing ",
           query_path.filename().string(),
           " against ",
           file.size(),
           " sketch(es): ",
           thresholds_v.size(),
           " lane(s), bins of ",
           bin_size,
           " k-mer(s), -l ",
           tau_bin * bin_size,
           ", ",
           pool.size(),
           " thread(s)");

  for (uint32_t i = 0; i < file.size(); ++i) {
    const Sketch sketch = file.open(i, SketchLoad::Buckets);
    const LLH<cmlane_t> llhf(sketch.get_k(),
                             sketch.get_h(),
                             sketch.get_rho(),
                             hdist_th,
                             make_lanes(thresholds_v),
                             true,
                             sketch.get_spurious_f(hdist_th));

    QSeq qs(query_path.string());
    bool more = true;
    while (more) {
      qs.clear();
      more = qs.read_next_batch();
      const vec<qseq_t>& batch_v = qs.get_batch_v();
      if (batch_v.empty()) break;
      for (const qseq_t& query : batch_v)
        trace_sequence(query, sketch, llhf, pool);
    }
  }
  os.flush();
}

TraceSC::TraceSC(CLI::App& sc)
{
  sc.validate_optional_arguments();
  sc.add_option("query-path", query_path, "Query FASTA/FASTQ file (+gzip) <path>")->required()->check(CLI::ExistingFile);
  sc.add_option("sketch-path", sketch_path, "Reference sketch container <path>")->required()->check(CLI::ExistingFile);
  sc.add_option("-l", tau, "Window length in k-mers for the rolling distance d_roll")->required()->check(CLI::PositiveNumber);
  sc.add_option("-b,--bin-shift", bin_shift, "Bin width as a power of two in k-mers (0 = one k-mer per bin) [3]")
    ->check(CLI::Range(0, 16));
  sc.add_option(
      "--thresholds",
      thresholds_v,
      "Up to eight distances in (1e-7, 0.4999999), one derivative lane each (columns C<i> and S<i>, in this order)")
    ->required()
    ->expected(1, static_cast<int>(max_lanes))
    ->check(CLI::Number);
  sc.callback([&]() {
    if (!validate_configuration()) exit_failure();
  });
}
