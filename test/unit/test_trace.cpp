// Tests for the hidden `trace` subcommand and its gnuplot wrapper. They drive ./gdiff, like the other
// CLI tests, on a synthetic pair: a random reference and a query that copies parts of it with
// substitutions, so the distances are finite and differ along the sequence.

#include "container.hpp"
#include "doctest/doctest.h"
#include "llh.hpp"
#include "sketch.hpp"
#include "test_util.hpp"
#include "utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

  namespace fs = std::filesystem;
  using row_t = std::vector<std::string>;

  constexpr uint32_t k_k = 27;
  constexpr uint64_t k_qlen = 120000;

  bool trace_cli_available() { return fs::exists("./gdiff"); }

  bool gnuplot_available() { return std::system("command -v gnuplot > /dev/null 2>&1") == 0; }

  row_t split_tabs(const std::string& line)
  {
    row_t fields;
    std::string field;
    for (const char c : line) {
      if (c == '\t') {
        fields.push_back(field);
        field.clear();
      } else {
        field += c;
      }
    }
    fields.push_back(field);
    return fields;
  }

  // A trace table: the provenance lines, the header, the settings metadata, then rows.
  struct table_t
  {
    std::string comment;
    row_t header;
    std::vector<row_t> rows;

    int col(const std::string& name) const
    {
      const auto it = std::find(header.begin(), header.end(), name);
      return it == header.end() ? -1 : static_cast<int>(it - header.begin());
    }
    double num(size_t r, const std::string& name) const
    {
      const std::string& v = rows[r][static_cast<size_t>(col(name))];
      return v == "NA" ? std::nan("") : std::stod(v);
    }
    const std::string& str(size_t r, const std::string& name) const { return rows[r][static_cast<size_t>(col(name))]; }
  };

  // Trace prints C/S with the same 5-digit precision as the rest of gdiff, so a reconstructed
  // derivative has to be rounded the same way before it is compared with the table.
  double as_printed(double value)
  {
    std::ostringstream os;
    set_output_precision(os);
    os << value;
    return std::stod(os.str());
  }

  table_t parse_table(const std::string& text)
  {
    table_t t;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
      if (line.rfind("# settings", 0) == 0) t.comment = line;
      if (line.empty() || line[0] == '#') continue;
      if (t.header.empty()) {
        t.header = split_tabs(line);
      } else {
        t.rows.push_back(split_tabs(line));
      }
    }
    return t;
  }

  std::string random_dna(std::mt19937_64& rng, size_t n)
  {
    static const char bases[] = "ACGT";
    std::string s(n, 'A');
    for (char& c : s)
      c = bases[rng() & 3];
    return s;
  }

  std::string mutate(std::string s, double rate, std::mt19937_64& rng)
  {
    static const char bases[] = "ACGT";
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (char& c : s) {
      if (u(rng) >= rate) continue;
      char n = bases[rng() & 3];
      while (n == c)
        n = bases[rng() & 3];
      c = n;
    }
    return s;
  }

  void write_records(const fs::path& path, const std::vector<std::pair<std::string, std::string>>& records)
  {
    std::ofstream out(path);
    for (const auto& [name, seq] : records) {
      out << '>' << name << '\n';
      for (size_t i = 0; i < seq.size(); i += 80)
        out << seq.substr(i, 80) << '\n';
    }
  }

  struct fixture_t
  {
    fs::path query;     // trace_q (120 kb), trace_n (an N run), both unrelated to each other
    fs::path ref;       // canonical, one sketch
    fs::path ref_sa;    // strand-aware, one sketch
    fs::path two_refs;  // canonical, two sketches
    bool ok = false;
  };

  bool sketch(const std::string& args)
  {
    return std::system(("./gdiff sketch -k 27 -w 31 -h 11 --frac 0.5 " + args + " >/dev/null 2>&1").c_str()) == 0;
  }

  const fixture_t& fixture()
  {
    static const fixture_t fx = [] {
      fixture_t f;
      std::mt19937_64 rng(2026);
      const std::string ref = random_dna(rng, 120000);
      const std::string other = random_dna(rng, 50000);
      std::string q = mutate(ref.substr(0, 60000), 0.02, rng) + random_dna(rng, 20000) + mutate(ref.substr(60000, 40000), 0.08, rng);
      std::string qn = random_dna(rng, 3000) + std::string(200, 'N') + random_dna(rng, 3000);
      f.query = test_util::path("trace_query.fa");
      write_records(f.query, {{"trace_q", q}, {"trace_n", qn}});
      const fs::path ref_fa = test_util::path("trace_ref.fa");
      const fs::path other_fa = test_util::path("trace_other.fa");
      write_records(ref_fa, {{"trace_ref", ref}});
      write_records(other_fa, {{"trace_other", other}});
      f.ref = test_util::path("trace_ref.gs");
      f.ref_sa = test_util::path("trace_ref_sa.gs");
      f.two_refs = test_util::path("trace_two.gs");
      f.ok = sketch("-i " + ref_fa.string() + " -o " + f.ref.string()) &&
             sketch("--no-canonical -i " + ref_fa.string() + " -o " + f.ref_sa.string()) &&
             sketch("-i " + ref_fa.string() + " " + other_fa.string() + " -o " + f.two_refs.string());
      return f;
    }();
    return fx;
  }

  bool run_gdiff(const std::string& args, const fs::path& out)
  {
    return std::system(("./gdiff " + args + " > " + out.string() + " 2>/dev/null").c_str()) == 0;
  }

  // The stdout of `gdiff <args>`, or empty when it failed.
  std::string gdiff_stdout(const std::string& args)
  {
    const fs::path out = test_util::path("trace_stdout.tsv");
    return run_gdiff(args, out) ? test_util::read_file(out) : std::string();
  }

  std::string trace_args(const fixture_t& fx, const std::string& opts, bool strand_aware = false)
  {
    return "trace " + fx.query.string() + " " + (strand_aware ? fx.ref_sa : fx.ref).string() + " " + opts;
  }

  uint64_t nbins_of(uint64_t len, uint32_t bin_shift)
  {
    const uint64_t enmers = len - k_k + 1;
    return (enmers + (uint64_t(1) << bin_shift) - 1) >> bin_shift;
  }

  // The rows of `t` whose column `name` equals `value`.
  table_t select_rows(const table_t& t, const std::string& name, const std::string& value)
  {
    table_t out;
    out.comment = t.comment;
    out.header = t.header;
    for (size_t r = 0; r < t.rows.size(); ++r)
      if (t.str(r, name) == value) out.rows.push_back(t.rows[r]);
    return out;
  }

  void write_table(const fs::path& path, const table_t& t)
  {
    std::ofstream out(path);
    const auto put_row = [&](const row_t& row) {
      for (size_t i = 0; i < row.size(); ++i)
        out << (i ? "\t" : "") << row[i];
      out << '\n';
    };
    if (!t.comment.empty()) out << t.comment << '\n';
    put_row(t.header);
    for (const row_t& row : t.rows)
      put_row(row);
  }

  std::string sketch_name(const fs::path& container, uint32_t i)
  {
    return Container(container.string()).open(i, SketchLoad::Buckets).get_rname();
  }

} // namespace

TEST_SUITE("trace")
{

TEST_CASE("table shape, coordinates and counts" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string out = gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.3 0.01"));
  REQUIRE_FALSE(out.empty());
  // The only comment is the thresholds, in the order given, ahead of the header.
  const std::string settings = "# settings\t-\t0.3\t0.01\n";
  CHECK(out.find(settings) != std::string::npos);
  CHECK(out.find(settings) > out.find("seq\t"));
  CHECK(std::count(out.begin(), out.end(), '#') == 3); // invocation, version, settings
  const table_t all = parse_table(out);

  // One numbered lane per threshold.
  const row_t expected{"seq",    "start",  "end",    "L",         "reference", "skip", "n_valid", "h0", "h1", "h2",
                       "h3",     "n_miss", "d_seq",  "d_roll",    "C1",        "C2",   "S1",      "S2"};
  CHECK(all.header == expected);
  for (const row_t& r : all.rows)
    CHECK(r.size() == all.header.size());

  // Every sequence, in file order, against the one sketch.
  const table_t t = select_rows(all, "seq", "trace_q");
  const table_t n = select_rows(all, "seq", "trace_n");
  REQUIRE(t.rows.size() == nbins_of(k_qlen, 3));
  CHECK(all.rows.size() == t.rows.size() + n.rows.size());
  CHECK(all.str(0, "seq") == "trace_q");
  CHECK(all.str(all.rows.size() - 1, "seq") == "trace_n");
  const std::string ref_name = sketch_name(fx.ref, 0);
  for (size_t r = 0; r < all.rows.size(); ++r)
    CHECK(all.str(r, "reference") == ref_name);

  uint64_t valid_total = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    CHECK(t.num(r, "start") == doctest::Approx(1.0 + 8.0 * static_cast<double>(r)));
    uint64_t classes = 0;
    for (const char* c : {"h0", "h1", "h2", "h3", "n_miss"})
      classes += static_cast<uint64_t>(t.num(r, c));
    CHECK(classes == static_cast<uint64_t>(t.num(r, "n_valid")));
    valid_total += static_cast<uint64_t>(t.num(r, "n_valid"));
  }
  CHECK(valid_total == k_qlen - k_k + 1); // random sequence: every k-mer is scanned
  CHECK(t.num(t.rows.size() - 1, "end") == doctest::Approx(static_cast<double>(k_qlen)));
  CHECK(std::isfinite(t.num(0, "d_seq")));
  CHECK(t.str(0, "d_roll") == "NA"); // the -l window does not fit at the start
  CHECK(std::isfinite(t.num(t.rows.size() / 6, "d_roll"))); // well inside the first, similar block

  // The 200 N run breaks the bins it covers; the clean sequence has none.
  size_t q_skips = 0;
  size_t nskips = 0;
  for (size_t r = 0; r < t.rows.size(); ++r)
    q_skips += t.str(r, "skip") == "1";
  for (size_t r = 0; r < n.rows.size(); ++r)
    nskips += n.str(r, "skip") == "1";
  CHECK(q_skips == 0);
  CHECK(nskips > 0);
}

TEST_CASE("derivative columns end at the whole-sequence derivative" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const table_t t =
    select_rows(parse_table(gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.3 0.01"))), "seq", "trace_q");
  REQUIRE_FALSE(t.rows.empty());

  const Sketch sk = Container(fx.ref.string()).open(0, SketchLoad::Buckets);
  const uint32_t th = 3;
  const double d_seq = t.num(0, "d_seq");
  const size_t last = t.rows.size() - 1;
  const std::vector<double> lanes{0.3, 0.01}; // lane i is the i-th threshold given, not the i-th smallest
  for (size_t i = 0; i < lanes.size(); ++i) {
    const double lane = lanes[i];
    const LLH<double> llhf(sk.get_k(), sk.get_h(), sk.get_rho(), th, lane, true, sk.get_spurious_f(th));
    double f = 0.0;
    double s = 0.0;
    for (size_t r = 0; r < t.rows.size(); ++r) {
      for (uint32_t x = 0; x <= th; ++x) {
        const double n = t.num(r, "h" + std::to_string(x));
        f += n * llhf.get_fdc(x);
        s += n * llhf.get_sdc(x);
      }
      f += t.num(r, "n_miss") * llhf.get_fdc();
      s += t.num(r, "n_miss") * llhf.get_sdc();
    }
    const std::string label = std::to_string(i + 1);
    // C is oriented so that a candidate interval is a drop: the sign flips above d_seq.
    const double expected_c = lane > d_seq ? -f : f;
    CHECK(std::abs(expected_c) > 100.0);
    CHECK(t.num(last, "C" + label) == doctest::Approx(as_printed(expected_c)));
    CHECK(t.num(last, "S" + label) == doctest::Approx(as_printed(s)));
  }
}

TEST_CASE("d_roll at -b 0 equals roll -s 1 on the matching window" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  constexpr uint64_t tau = 300;
  const table_t t =
    select_rows(parse_table(gdiff_stdout(trace_args(fx, "-l 300 -b 0 --thresholds 0.05"))), "seq", "trace_q");
  REQUIRE(t.rows.size() == k_qlen - k_k + 1);

  const std::string roll_out = gdiff_stdout("roll " + fx.query.string() + " " + fx.ref.string() + " -l 300 -s 1");
  REQUIRE_FALSE(roll_out.empty());
  std::map<uint64_t, double> roll_d; // 1-based window start -> d
  std::istringstream in(roll_out);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    const row_t f = split_tabs(line);
    if (f.size() == 6 && f[0] == "trace_q" && f[5] != "d") roll_d[std::stoull(f[1])] = f[5] == "NA" ? std::nan("") : std::stod(f[5]);
  }
  REQUIRE_FALSE(roll_d.empty());

  // A window of w bins starts (w - 1) / 2 bins before the row's bin.
  const uint64_t before = (tau - 1) / 2;
  size_t compared = 0;
  size_t rows_seen = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    const uint64_t start = static_cast<uint64_t>(t.num(r, "start"));
    if (start < 30000 || start > 30200) continue;
    ++rows_seen;
    const auto it = roll_d.find(start - before);
    REQUIRE(it != roll_d.end());
    const double d = t.num(r, "d_roll");
    if (std::isnan(it->second)) {
      CHECK(std::isnan(d));
    } else {
      CHECK(d == doctest::Approx(it->second).epsilon(1e-5));
      ++compared;
    }
  }
  CHECK(rows_seen > 100);
  CHECK(compared > 50);
}

TEST_CASE("threads do not change the table" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string opts = " -l 400 -b 2 --thresholds 0.02 0.2";
  const std::string one = gdiff_stdout("--num-threads 1 " + trace_args(fx, opts));
  const std::string four = gdiff_stdout("--num-threads 4 " + trace_args(fx, opts));
  REQUIRE_FALSE(one.empty());
  CHECK(test_util::strip_comments(one) == test_util::strip_comments(four));
}

TEST_CASE("--thresholds before the positionals does not swallow them" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string tail = "-l 400 -b 3";
  const std::string after = gdiff_stdout(trace_args(fx, tail + " --thresholds 0.02 0.2"));
  const std::string before = gdiff_stdout("trace --thresholds 0.02 0.2 " + fx.query.string() + " " + fx.ref.string() + " " + tail);
  REQUIRE_FALSE(after.empty());
  CHECK(test_util::strip_comments(before) == test_util::strip_comments(after));
}

TEST_CASE("a strand-aware sketch gets strand columns and one row per strand" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const table_t all = parse_table(gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.02 0.2", true)));
  REQUIRE(all.col("strand") == 4);
  REQUIRE(all.col("C") == 5);
  const table_t t = select_rows(all, "seq", "trace_q");
  CHECK(t.rows.size() == 2 * nbins_of(k_qlen, 3));

  size_t fw = 0;
  size_t rc = 0;
  size_t closer = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    (t.str(r, "strand") == "+" ? fw : rc) += 1;
    // The query copies the reference as is, so the forward strand is the closer one.
    if (t.str(r, "C") == "1") {
      CHECK(t.str(r, "strand") == "+");
      ++closer;
    }
  }
  CHECK(fw == nbins_of(k_qlen, 3));
  CHECK(rc == nbins_of(k_qlen, 3));
  CHECK(closer == fw);
}

TEST_CASE("every sketch of the container is traced, named in the reference column" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string name0 = sketch_name(fx.two_refs, 0);
  const std::string name1 = sketch_name(fx.two_refs, 1);
  REQUIRE(name0 != name1);
  const table_t all =
    parse_table(gdiff_stdout("trace " + fx.query.string() + " " + fx.two_refs.string() + " -l 400 -b 3 --thresholds 0.02"));
  const table_t first = select_rows(all, "reference", name0);
  const table_t second = select_rows(all, "reference", name1);
  const uint64_t per_ref = nbins_of(k_qlen, 3) + nbins_of(6200, 3);
  REQUIRE(first.rows.size() == per_ref);
  REQUIRE(second.rows.size() == per_ref);
  CHECK(all.rows.size() == 2 * per_ref);
  CHECK(all.str(0, "reference") == name0); // one block per sketch, in container order
  CHECK(all.str(all.rows.size() - 1, "reference") == name1);

  // trace_q copies the first genome, so only that block has a distance for it; the other genome is unrelated.
  CHECK(select_rows(first, "seq", "trace_q").str(0, "d_seq") != select_rows(second, "seq", "trace_q").str(0, "d_seq"));
}

TEST_CASE("bad options fail" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string ok = "-l 400 --thresholds 0.02";
  REQUIRE_FALSE(gdiff_stdout(trace_args(fx, ok)).empty());

  CHECK(gdiff_stdout(trace_args(fx, "-l 400")).empty());                // no --thresholds
  CHECK(gdiff_stdout(trace_args(fx, "--thresholds 0.02")).empty());     // no -l
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0")).empty());
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.5")).empty());
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " -b 17")).empty());
  CHECK_FALSE(gdiff_stdout(trace_args(fx, ok + " -b 16")).empty());
}

TEST_CASE("trace is hidden from the top-level help" * doctest::skip(!trace_cli_available()))
{
  const std::string help = gdiff_stdout("--help");
  REQUIRE_FALSE(help.empty());
  CHECK(help.find("SUBCOMMANDS") != std::string::npos);
  CHECK(help.find("trace") == std::string::npos);
}

TEST_CASE("gtrace.sh picks a reference, sequence and region, and renders" *
          doctest::skip(!trace_cli_available() || !gnuplot_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string quiet = " >/dev/null 2>&1";
  const auto ok = [&](const std::string& args) { return std::system(("test/gtrace.sh " + args + quiet).c_str()) == 0; };
  const auto same = [](const fs::path& a, const fs::path& b) { return test_util::read_file(a) == test_util::read_file(b); };

  const fs::path tsv = test_util::path("gtrace_in.tsv");
  REQUIRE(run_gdiff(trace_args(fx, "-l 400 -b 4 --thresholds 0.02 0.2"), tsv));
  const table_t full = parse_table(test_util::read_file(tsv));

  const fs::path png = test_util::path("gtrace_a.png");
  const fs::path svg = test_util::path("gtrace_b.svg");
  const fs::path pdf = test_util::path("gtrace_c.pdf");
  const fs::path quoted_svg = test_util::path("gtrace \"quoted\\name.svg");
  REQUIRE(ok(tsv.string() + " -o " + png.string()));
  REQUIRE(ok("-o " + svg.string() + " < " + tsv.string()));
  REQUIRE(ok(tsv.string() + " -o " + pdf.string()));
  REQUIRE(ok(tsv.string() + " -o '" + quoted_svg.string() + "'"));
  std::ifstream png_in(png, std::ios::binary);
  unsigned char hdr[24] = {};
  png_in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
  CHECK(((hdr[16] << 24) | (hdr[17] << 16) | (hdr[18] << 8) | hdr[19]) == 2800);
  CHECK(fs::file_size(svg) > 1000);
  CHECK(same(svg, quoted_svg));
  CHECK(test_util::read_file(pdf).substr(0, 4) == "%PDF");

  // Each filter gives the plot of a table already reduced to those rows (the first reference and
  // sequence are the default).
  const table_t q_rows = select_rows(full, "seq", "trace_q");
  const fs::path by_default = test_util::path("gtrace_d.png");
  REQUIRE(ok(tsv.string() + " --seq trace_q -o " + by_default.string()));
  CHECK(same(png, by_default));

  table_t pre;
  pre.comment = full.comment;
  pre.header = full.header;
  for (const row_t& r : q_rows.rows) {
    const uint64_t start = std::stoull(r[static_cast<size_t>(full.col("start"))]);
    const uint64_t end = std::stoull(r[static_cast<size_t>(full.col("end"))]);
    if (start <= 52000 && end >= 50000) pre.rows.push_back(r);
  }
  REQUIRE(pre.rows.size() > 10);
  const fs::path pre_tsv = test_util::path("gtrace_pre.tsv");
  write_table(pre_tsv, pre);
  const fs::path pre_png = test_util::path("gtrace_pre.png");
  const fs::path kb_png = test_util::path("gtrace_kb.png");
  const fs::path bp_png = test_util::path("gtrace_bp.png");
  const fs::path other_png = test_util::path("gtrace_other.png");
  REQUIRE(ok(pre_tsv.string() + " -o " + pre_png.string()));
  REQUIRE(ok(tsv.string() + " --seq trace_q --region 50kb 52kb -o " + kb_png.string()));
  REQUIRE(ok(tsv.string() + " --seq trace_q --region 50000 52000 -o " + bp_png.string()));
  REQUIRE(ok(tsv.string() + " --seq trace_q --region 10kb 12kb -o " + other_png.string()));
  CHECK(same(pre_png, kb_png));
  CHECK(same(pre_png, bp_png));
  CHECK_FALSE(same(pre_png, other_png));

  const fs::path ntsv = test_util::path("gtrace_n.tsv");
  write_table(ntsv, select_rows(full, "seq", "trace_n"));
  const fs::path npre = test_util::path("gtrace_n_pre.png");
  const fs::path nsel = test_util::path("gtrace_n_sel.png");
  REQUIRE(ok(ntsv.string() + " -o " + npre.string()));
  REQUIRE(ok(tsv.string() + " --seq trace_n -o " + nsel.string()));
  CHECK(same(npre, nsel));

  // --ref picks one sketch of several.
  const fs::path two_tsv = test_util::path("gtrace_two.tsv");
  REQUIRE(run_gdiff("trace " + fx.query.string() + " " + fx.two_refs.string() + " -l 400 -b 4 --thresholds 0.02 0.2", two_tsv));
  const std::string name0 = sketch_name(fx.two_refs, 0);
  const table_t two = parse_table(test_util::read_file(two_tsv));
  const fs::path ref0_tsv = test_util::path("gtrace_ref0.tsv");
  write_table(ref0_tsv, select_rows(select_rows(two, "reference", name0), "seq", "trace_q"));
  const fs::path ref0_pre = test_util::path("gtrace_ref0_pre.png");
  const fs::path ref0_sel = test_util::path("gtrace_ref0_sel.png");
  REQUIRE(ok(ref0_tsv.string() + " -o " + ref0_pre.string()));
  REQUIRE(ok(two_tsv.string() + " --ref " + name0 + " --seq trace_q -o " + ref0_sel.string()));
  CHECK(same(ref0_pre, ref0_sel));

  // A strand-aware table has both strands; only the closer one is drawn.
  const fs::path sa_tsv = test_util::path("gtrace_sa.tsv");
  REQUIRE(run_gdiff(trace_args(fx, "-l 400 -b 4 --thresholds 0.02 0.2", true), sa_tsv));
  const table_t sa = select_rows(parse_table(test_util::read_file(sa_tsv)), "seq", "trace_q");
  table_t closer = sa;
  closer.rows.clear();
  for (size_t r = 0; r < sa.rows.size(); ++r)
    if (sa.str(r, "C") == "1") closer.rows.push_back(sa.rows[r]);
  REQUIRE(closer.rows.size() == sa.rows.size() / 2);
  const fs::path sa_pre_tsv = test_util::path("gtrace_sa_pre.tsv");
  write_table(sa_pre_tsv, closer);
  const fs::path sa_pre = test_util::path("gtrace_sa_pre.png");
  const fs::path sa_sel = test_util::path("gtrace_sa_sel.png");
  REQUIRE(ok(sa_pre_tsv.string() + " -o " + sa_pre.string()));
  REQUIRE(ok(sa_tsv.string() + " --seq trace_q -o " + sa_sel.string()));
  CHECK(same(sa_pre, sa_sel));

  table_t relabeled = full;
  relabeled.comment = "# settings\t-\t0.2\t0.02";
  const fs::path relabeled_tsv = test_util::path("gtrace_relabeled.tsv");
  const fs::path relabeled_png = test_util::path("gtrace_relabeled.png");
  write_table(relabeled_tsv, relabeled);
  REQUIRE(ok(relabeled_tsv.string() + " -o " + relabeled_png.string()));
  CHECK_FALSE(same(png, relabeled_png));

  for (const char* comment : {"", "# settings\t-\t0.02", "# settings\t-\t0.02\t0.2\t0.3", "# settings\t-\t0.02\tinvalid"}) {
    table_t bad = full;
    bad.comment = comment;
    const fs::path bad_tsv = test_util::path("gtrace_bad.tsv");
    write_table(bad_tsv, bad);
    CHECK_FALSE(ok(bad_tsv.string() + " -o " + png.string()));
  }
  const std::string in = tsv.string() + " -o " + png.string();
  CHECK_FALSE(ok(in + " --seq nope"));
  CHECK_FALSE(ok(in + " --ref nope"));
  CHECK_FALSE(ok(in + " --seq trace_q --region 900kb 950kb"));
  CHECK_FALSE(ok(in + " --region x 5kb"));
  CHECK_FALSE(ok(in + " --region 1.2.3kb 5kb"));
  CHECK_FALSE(ok(in + " --region 52000 50000"));
  CHECK_FALSE(ok(in + " --region 0 0"));
  CHECK_FALSE(ok(in + " --region 5kb"));
  CHECK_FALSE(ok(in + " --bogus"));
  CHECK_FALSE(ok(tsv.string() + " -o " + test_util::path("gtrace_bad.jpg").string()));
  CHECK_FALSE(ok(test_util::path("gtrace_missing.tsv").string() + " -o " + png.string()));
}

} // TEST_SUITE
