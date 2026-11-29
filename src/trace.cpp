#include "trace.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <optional>

#include "distance.hpp"
#include "msg.hpp"
#include "random.hpp"
#include "records.hpp"
#include "scan.hpp"
#include "utils.hpp"

namespace {

  constexpr uint64_t max_bin_shift = 16;
  constexpr size_t max_lanes = rwidth;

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

  std::optional<uint64_t> parse_coordinate(const str& text)
  {
    size_t i = 0;
    while (i < text.size() && (std::isdigit(static_cast<unsigned char>(text[i])) || text[i] == '.'))
      ++i;
    const str number = text.substr(0, i);
    str unit = text.substr(i);
    std::transform(unit.begin(), unit.end(), unit.begin(), [](unsigned char c) { return std::tolower(c); });

    long double factor = 1.0L;
    if (unit == "k" || unit == "kb") {
      factor = 1e3L;
    } else if (unit == "m" || unit == "mb") {
      factor = 1e6L;
    } else if (!unit.empty() && unit != "b" && unit != "bp") {
      return std::nullopt;
    }
    const auto ndots = std::count(number.begin(), number.end(), '.');
    if (number.size() == static_cast<size_t>(ndots) || ndots > 1) return std::nullopt;

    const long double value = std::strtold(number.c_str(), nullptr) * factor;
    if (!(value < 1e15L)) return std::nullopt;
    const long double whole = std::roundl(value);
    if (std::fabs(value - whole) > 1e-6L) return std::nullopt;
    return static_cast<uint64_t>(whole);
  }

  void put(tsv_row& row, double value)
  {
    if (std::isfinite(value)) {
      row(value);
    } else {
      row("NA");
    }
  }

}

bool TraceSC::validate_configuration()
{
  bool is_valid = true;
  auto require = [&](bool condition, const auto&... msg) {
    if (condition) return;
    is_valid = false;
    error_msg(msg...);
  };

  require(opts.bin_shift <= max_bin_shift, "-b/--bin-shift must be in [0, ", max_bin_shift, "]; got ", opts.bin_shift);
  require(opts.hdist_th <= hdist_bound, "--hdist-th must be in [0, ", hdist_bound, "]; got ", opts.hdist_th);

  const vec<double>& th_v = opts.thresholds_v;
  require(!th_v.empty() && th_v.size() <= max_lanes, "--thresholds takes 1 to ", max_lanes, " values; got ", th_v.size());
  require(std::all_of(th_v.begin(), th_v.end(), [](double t) { return t > LB && t < UB; }),
          "--thresholds must be in (",
          std::setprecision(8),
          LB,
          ", ",
          UB,
          ").");
  if (!is_valid) return false;
  thresholds_sorted_v = th_v;
  std::sort(thresholds_sorted_v.begin(), thresholds_sorted_v.end());
  require(std::adjacent_find(thresholds_sorted_v.begin(), thresholds_sorted_v.end()) == thresholds_sorted_v.end(),
          "--thresholds values must be unique");

  for (int precision = 6; precision <= std::numeric_limits<double>::max_digits10; ++precision) {
    lane_labels_v.clear();
    for (const double t : thresholds_sorted_v)
      lane_labels_v.push_back(concat_msg(std::setprecision(precision), t));
    if (std::adjacent_find(lane_labels_v.begin(), lane_labels_v.end()) == lane_labels_v.end()) break;
  }

  if (!region_text_v.empty()) {
    require(region_text_v.size() == 2, "--region takes START and END");
    region_v.clear();
    for (size_t i = 0; i < region_text_v.size(); ++i) {
      const std::optional<uint64_t> bp = parse_coordinate(region_text_v[i]);
      require(bp.has_value(), "Invalid region coordinate: ", region_text_v[i]);
      if (bp) region_v.push_back(*bp);
    }
    if (region_v.size() == 2) {
      require(region_v[0] >= 1, "--region START must be at least 1 (1-based); got ", region_v[0]);
      require(region_v[0] <= region_v[1], "--region START must not exceed END; got ", region_v[0], " ", region_v[1]);
    }
    require(!seq_name.empty(), "--region needs --seq.");
  }
  return is_valid;
}

uint32_t TraceSC::resolve_reference(const Container& file) const
{
  const uint32_t n = file.size();
  if (reference.empty()) {
    if (n == 1) return 0;
    error_exit("Use -r to select a reference.");
  }

  for (uint32_t i = 0; i < n; ++i)
    if (file.open(i, SketchLoad::Buckets).get_rname() == reference) return i;

  const bool numeric = std::all_of(reference.begin(), reference.end(), [](unsigned char c) { return std::isdigit(c); });
  if (numeric && reference.size() <= 18) {
    const uint64_t ix = std::stoull(reference);
    if (ix < n) return static_cast<uint32_t>(ix);
    error_exit(concat_msg("Sketch index ", ix, " is out of range; the container has ", n, " sketch(es)"));
  }
  error_exit("No sketch named '" + reference + "' in " + sketch_path.string());
}

void TraceSC::write_header(std::ostream& os, bool canonical) const
{
  tsv_row row(os);
  row("seq")("start")("end");
  if (!canonical) row("strand")("is_rc");
  row("skip")("n_valid");
  for (uint32_t x = 0; x <= opts.hdist_th; ++x)
    row(concat_msg("h", x));
  row("n_miss")("d_seq")("d_roll");
  for (const str& label : lane_labels_v)
    row("C_" + label);
  for (const str& label : lane_labels_v)
    row("S_" + label);
  os << '\n';
}

void TraceSC::write_strand(const qseq_t& query,
                           const Sketch& sketch,
                           const LLH<cmlane_t>& llhf,
                           const strand_view_t& view,
                           uint64_t enmers,
                           uint64_t row_lo,
                           uint64_t row_hi,
                           ThreadPool& pool) const
{
  const IntExt<cmlane_t>& ext = view.ext;
  const uint64_t nbins = ext.get_nbins();
  const uint64_t tau_bin = bins_for(opts.tau, opts.bin_shift);
  const uint64_t before = (tau_bin - 1) / 2;
  const uint64_t nrows = row_hi - row_lo;
  const uint32_t k = sketch.get_k();

  vec<double> d_roll_v(nrows, nanx());
  pool.parallel_for(nrows, 64, [&](uint64_t r) {
    const uint64_t i = row_lo + r;
    if (i < before) return;
    const uint64_t a = i - before;
    if (a + tau_bin > nbins) return;
    const counts_t c = ext.counts({a, a + tau_bin});
    d_roll_v[r] = llhf.mle(c.hist.data(), c.u);
  });

  const vec<cmlane_t>& fdps_v = ext.get_fdps_v();
  const vec<cmlane_t>& sdps_v = ext.get_sdps_v();
  const size_t nlanes = thresholds_sorted_v.size();
  std::ostream& os = *output_stream;
  for (uint64_t r = 0; r < nrows; ++r) {
    const uint64_t i = row_lo + r;
    const counts_t c = ext.counts({i, i + 1});
    const interval_t bp = bins_to_sequence_coordinates({i, i + 1}, opts.bin_shift, enmers, k);

    tsv_row row(os);
    row(query.qid)(bp.a)(bp.b);
    if (!sketch.is_canonical()) row(view.strand)(static_cast<uint32_t>(view.is_rc));
    row(static_cast<uint32_t>(ext.is_skip(i)))(c.v + c.u);
    for (uint32_t x = 0; x <= opts.hdist_th; ++x)
      row(c.hist[x]);
    row(c.u);
    put(row, view.d_seq);
    put(row, d_roll_v[r]);
    for (size_t lane = 0; lane < nlanes; ++lane)
      put(row, fdps_v[i + 1][lane]);
    for (size_t lane = 0; lane < nlanes; ++lane)
      put(row, sdps_v[i + 1][lane]);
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
  const uint64_t nbins = bins_for(enmers, opts.bin_shift);
  if (bins_for(opts.tau, opts.bin_shift) > nbins) warn_msg("query ", query.qid, ": -l exceeds the sequence; d_roll is NA");

  uint64_t row_lo = 0;
  uint64_t row_hi = nbins;
  if (!region_v.empty()) {
    row_lo = nbins;
    row_hi = 0;
    for (uint64_t i = 0; i < nbins; ++i) {
      const interval_t bp = bins_to_sequence_coordinates({i, i + 1}, opts.bin_shift, enmers, k);
      if (bp.b < region_v[0]) continue;
      if (bp.a > region_v[1]) break;
      row_lo = std::min(row_lo, i);
      row_hi = i + 1;
    }
    if (row_lo >= row_hi) {
      warn_msg(
        "query ", query.qid, ": --region ", region_v[0], " ", region_v[1], " lies outside the sequence (length ", len, ")");
      return;
    }
  }

  const size_t nact = thresholds_sorted_v.size();
  const scan_ctx_t ctx = make_scan_ctx(sketch, opts.bin_shift, opts.hdist_th);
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

  write_strand(query, sketch, llhf, {fw, false, report_strand(false, d_diff), d_fw}, enmers, row_lo, row_hi, pool);
  if (rc) write_strand(query, sketch, llhf, {*rc, true, report_strand(true, d_diff), d_rc}, enmers, row_lo, row_hi, pool);
}

void TraceSC::trace()
{
  if (!check_input_type(query_path, input_type::sequence, "Query")) exit_failure();
  if (!check_input_type(sketch_path, input_type::container, "Reference")) exit_failure();
  const Container file(sketch_path);
  if (file.size() == 0) error_exit("Container has no sketches: " + sketch_path.string());

  const Sketch sketch = file.open(resolve_reference(file), SketchLoad::Buckets);
  const uint32_t k = sketch.get_k();
  const uint32_t h = sketch.get_h();
  if (opts.hdist_th > k - h)
    error_exit(concat_msg("--hdist-th ", opts.hdist_th, " exceeds k - h = ", k - h, " for this sketch"));

  const uint64_t bin_size = uint64_t(1) << opts.bin_shift;
  const uint64_t tau_bin = bins_for(opts.tau, opts.bin_shift);
  if (tau_bin * bin_size != opts.tau)
    warn_msg("-l ", opts.tau, " is rounded up to ", tau_bin * bin_size, " k-mers: windows span whole bins of ", bin_size);

  const LLH<cmlane_t> llhf(
    k, h, sketch.get_rho(), opts.hdist_th, make_lanes(thresholds_sorted_v), true, sketch.get_spurious_f(opts.hdist_th));

  QSeq qs(query_path.string());
  open_output(output_file, output_path, output_stream);
  std::ostream& os = *output_stream;
  set_precision(os, 7);
  write_header(os, sketch.is_canonical());

  ThreadPool pool(std::max(1u, num_threads));
  info_msg("Tracing ",
           query_path.filename().string(),
           " against ",
           sketch.get_rname(),
           ": ",
           thresholds_sorted_v.size(),
           " lane(s), bins of ",
           bin_size,
           " k-mer(s), -l ",
           tau_bin * bin_size,
           ", ",
           pool.size(),
           " thread(s)");

  bool matched = seq_name.empty();
  bool more = true;
  while (more && (seq_name.empty() || !matched)) {
    qs.clear();
    more = qs.read_next_batch();
    const vec<qseq_t>& batch_v = qs.get_batch_v();
    if (batch_v.empty()) break;
    for (const qseq_t& query : batch_v) {
      if (!seq_name.empty()) {
        if (matched || query.qid != seq_name) continue;
        matched = true;
      }
      trace_sequence(query, sketch, llhf, pool);
    }
  }
  if (!matched) error_exit("Sequence '" + seq_name + "' not found in " + query_path.string());
  os.flush();
}

TraceSC::TraceSC(CLI::App& sc)
{
  sc.validate_optional_arguments();
  sc.add_option("query", query_path, "Query FASTA/FASTQ (+gzip) <path>")->required()->check(CLI::ExistingFile);
  sc.add_option("ref", sketch_path, "Reference sketch container <path>")->required()->check(CLI::ExistingFile);
  sc.add_option("-r,--reference", reference, "Sketch name or 0-based index (needed when the container has several)");
  sc.add_option("--seq", seq_name, "Only trace the query sequence with this name [all]");
  sc.add_option("--region",
                region_text_v,
                "Only report bins overlapping START END (1-based, inclusive, in bp). "
                "The k/kb and m/mb suffixes are allowed (e.g. 49.2kb 52kb). Requires --seq.")
    ->expected(2)
    ->check([](const str& text) { return parse_coordinate(text) ? str() : "Invalid coordinate: " + text; }, "COORDINATE");
  sc.add_option("-l", opts.tau, "Window length in k-mers for the rolling distance d_roll")
    ->required()
    ->check(CLI::PositiveNumber);
  sc.add_option("-b,--bin-shift", opts.bin_shift, "Bin width as a power of two in k-mers (0 = one k-mer per bin) [3]");
  sc.add_option("--thresholds",
                opts.thresholds_v,
                "Up to eight distinct distances in (1e-7, 0.4999999), one derivative lane (columns C_<t> and S_<t>) each")
    ->required()
    ->expected(1, static_cast<int>(max_lanes))
    ->check(CLI::Number);
  sc.add_option("--hdist-th", opts.hdist_th, "Maximum Hamming distance for a k-mer to match [3]");
  sc.add_option("-o,--output,--output-path", output_path, "Write output to a file at <path> (use - for stdout) [stdout]");
  sc.callback([&]() {
    if (!validate_configuration()) exit_failure();
  });
}
