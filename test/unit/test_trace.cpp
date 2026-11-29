// Tests for the hidden `trace` subcommand and its gnuplot wrapper. They drive ./gdiff, like the map
// CLI tests, on a synthetic pair: a random reference and a query that copies parts of it with
// substitutions, so the distances are finite and differ along the sequence.

#include "container.hpp"
#include "doctest/doctest.h"
#include "llh.hpp"
#include "sketch.hpp"
#include "test_util.hpp"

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

  // A trace table: header, then rows. `#` lines (there should be none) are skipped.
  struct table_t
  {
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

  table_t parse_table(const std::string& text)
  {
    table_t t;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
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
    return std::system(("./gdiff sketch -k 27 -w 31 -h 11 " + args + " >/dev/null 2>&1").c_str()) == 0;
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

} // namespace

TEST_SUITE("trace")
{

TEST_CASE("table shape, coordinates and counts" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string out = gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.3 0.01 --seq trace_q"));
  REQUIRE_FALSE(out.empty());
  CHECK(out.find('#') == std::string::npos); // a pure table: no provenance or metadata lines
  const table_t t = parse_table(out);

  // Lanes are sorted by distance, whatever order they were given in.
  const row_t expected{"seq", "start", "end", "skip", "n_valid", "h0", "h1", "h2", "h3", "n_miss", "d_seq",
                       "d_roll", "C_0.01", "C_0.3", "S_0.01", "S_0.3"};
  CHECK(t.header == expected);
  REQUIRE(t.rows.size() == nbins_of(k_qlen, 3));
  for (const row_t& r : t.rows)
    CHECK(r.size() == t.header.size());

  uint64_t valid_total = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    CHECK(t.str(r, "seq") == "trace_q");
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
}

TEST_CASE("derivative columns end at the whole-sequence derivative" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const table_t t = parse_table(gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.01 0.3 --seq trace_q")));
  REQUIRE_FALSE(t.rows.empty());

  const Sketch sk = Container(fx.ref.string()).open(0, SketchLoad::Buckets);
  const uint32_t th = 3;
  const double d_seq = t.num(0, "d_seq");
  const size_t last = t.rows.size() - 1;
  for (const double lane : {0.01, 0.3}) {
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
    const std::string label = lane == 0.01 ? "0.01" : "0.3";
    // C is oriented so that a candidate interval is a drop: the sign flips above d_seq.
    const double expected_c = lane > d_seq ? -f : f;
    CHECK(std::abs(expected_c) > 100.0);
    CHECK(t.num(last, "C_" + label) == doctest::Approx(expected_c).epsilon(1e-5));
    CHECK(t.num(last, "S_" + label) == doctest::Approx(s).epsilon(1e-5));
  }
}

TEST_CASE("d_roll at -b 0 equals roll -s 1 on the matching window" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  constexpr uint64_t tau = 300;
  const table_t t = parse_table(gdiff_stdout(
    trace_args(fx, "-l 300 -b 0 --thresholds 0.05 --seq trace_q --region 30000 30200")));
  REQUIRE(t.rows.size() > 100);

  const std::string roll_out = gdiff_stdout("roll " + fx.query.string() + " " + fx.ref.string() + " -l 300 -s 1");
  REQUIRE_FALSE(roll_out.empty());
  std::map<uint64_t, double> roll_d; // 1-based window start -> d
  std::istringstream in(roll_out);
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    const row_t f = split_tabs(line);
    if (f.size() == 5 && f[0] == "trace_q" && f[4] != "d") roll_d[std::stoull(f[1])] = f[4] == "NA" ? std::nan("") : std::stod(f[4]);
  }
  REQUIRE_FALSE(roll_d.empty());

  // A window of w bins starts (w - 1) / 2 bins before the row's bin.
  const uint64_t before = (tau - 1) / 2;
  size_t compared = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    const uint64_t start = static_cast<uint64_t>(t.num(r, "start"));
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
  CHECK(compared > 50);
}

TEST_CASE("--region keeps exactly the overlapping rows of the full trace" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string base = "-l 400 -b 4 --thresholds 0.02 0.2 --seq trace_q";
  const table_t full = parse_table(gdiff_stdout(trace_args(fx, base)));
  const table_t part = parse_table(gdiff_stdout(trace_args(fx, base + " --region 50000 52000")));
  REQUIRE_FALSE(part.rows.empty());
  REQUIRE(part.rows.size() < full.rows.size());

  std::vector<row_t> expected;
  for (const row_t& r : full.rows) {
    const uint64_t start = std::stoull(r[static_cast<size_t>(full.col("start"))]);
    const uint64_t end = std::stoull(r[static_cast<size_t>(full.col("end"))]);
    if (start <= 52000 && end >= 50000) expected.push_back(r);
  }
  CHECK(part.rows == expected);
}

TEST_CASE("--region accepts k/kb/m/mb suffixes" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string base = "-l 400 -b 4 --thresholds 0.02 0.2 --seq trace_q";
  const std::string plain = gdiff_stdout(trace_args(fx, base + " --region 50000 52000"));
  REQUIRE_FALSE(plain.empty());
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 50kb 52kb")) == plain);
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 50K 52Kb")) == plain);
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 50.0k 52000bp")) == plain);
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 0.05m 0.052mb")) == plain);
  // The list ends at the first non-coordinate, so --region may come before the positionals.
  const std::string before = gdiff_stdout("trace --region 50kb 52kb " + fx.query.string() + " " + fx.ref.string() +
                                          " -l 400 -b 4 --thresholds 0.02 0.2 --seq trace_q");
  CHECK(before == plain);

  // Not a whole number of bp, or not a number.
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 1.2345kb 3kb")).empty());
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 1.5 3000")).empty());
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 1x 3kb")).empty());
  CHECK(gdiff_stdout(trace_args(fx, base + " --region kb 3kb")).empty());
  CHECK(gdiff_stdout(trace_args(fx, base + " --region 5kb")).empty());
}

TEST_CASE("--seq restricts to one sequence and sequences are independent" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string base = "-l 400 -b 3 --thresholds 0.02 0.2";
  const table_t all = parse_table(gdiff_stdout(trace_args(fx, base)));
  const table_t q = parse_table(gdiff_stdout(trace_args(fx, base + " --seq trace_q")));
  const table_t n = parse_table(gdiff_stdout(trace_args(fx, base + " --seq trace_n")));
  REQUIRE_FALSE(q.rows.empty());
  REQUIRE_FALSE(n.rows.empty());
  CHECK(all.rows.size() == q.rows.size() + n.rows.size());

  std::vector<row_t> joined = q.rows;
  joined.insert(joined.end(), n.rows.begin(), n.rows.end());
  CHECK(all.rows == joined);

  // The 200 N run breaks the bins it covers; the clean sequence has none.
  size_t q_skips = 0;
  size_t n_skips = 0;
  for (size_t r = 0; r < q.rows.size(); ++r)
    q_skips += q.str(r, "skip") == "1";
  for (size_t r = 0; r < n.rows.size(); ++r)
    n_skips += n.str(r, "skip") == "1";
  CHECK(q_skips == 0);
  CHECK(n_skips > 0);
}

TEST_CASE("threads and -o do not change the table" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string opts = " -l 400 -b 2 --thresholds 0.02 0.2 --seq trace_q";
  const std::string one = gdiff_stdout("--num-threads 1 " + trace_args(fx, opts));
  const std::string four = gdiff_stdout("--num-threads 4 " + trace_args(fx, opts));
  REQUIRE_FALSE(one.empty());
  CHECK(one == four);

  const fs::path file = test_util::path("trace_o.tsv");
  REQUIRE(run_gdiff(trace_args(fx, opts) + " -o " + file.string(), test_util::path("trace_devnull.txt")));
  CHECK(test_util::read_file(file) == one);
}

TEST_CASE("--thresholds before the positionals does not swallow them" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string tail = "-l 400 -b 3 --seq trace_q";
  const std::string after = gdiff_stdout(trace_args(fx, tail + " --thresholds 0.02 0.2"));
  const std::string before = gdiff_stdout("trace --thresholds 0.02 0.2 " + fx.query.string() + " " + fx.ref.string() + " " + tail);
  REQUIRE_FALSE(after.empty());
  CHECK(before == after);
}

TEST_CASE("a strand-aware sketch gets strand columns and one row per strand" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const table_t t = parse_table(gdiff_stdout(trace_args(fx, "-l 400 -b 3 --thresholds 0.02 0.2 --seq trace_q", true)));
  REQUIRE(t.col("strand") == 3);
  REQUIRE(t.col("is_rc") == 4);
  CHECK(t.rows.size() == 2 * nbins_of(k_qlen, 3));

  size_t fw = 0;
  size_t rc = 0;
  size_t closer = 0;
  for (size_t r = 0; r < t.rows.size(); ++r) {
    (t.str(r, "is_rc") == "0" ? fw : rc) += 1;
    // The query copies the reference as is, so the forward strand is the closer one.
    if (t.str(r, "strand") == "+") {
      CHECK(t.str(r, "is_rc") == "0");
      ++closer;
    }
  }
  CHECK(fw == nbins_of(k_qlen, 3));
  CHECK(rc == nbins_of(k_qlen, 3));
  CHECK(closer == fw);
}

TEST_CASE("-r picks a sketch by name or index" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const Container file(fx.two_refs.string());
  REQUIRE(file.size() == 2);
  const std::string name0 = file.open(0, SketchLoad::Buckets).get_rname();
  const std::string name1 = file.open(1, SketchLoad::Buckets).get_rname();
  const std::string base = "trace " + fx.query.string() + " " + fx.two_refs.string() + " -l 400 -b 3 --thresholds 0.02 --seq trace_q";

  const std::string by_index = gdiff_stdout(base + " -r 0");
  REQUIRE_FALSE(by_index.empty());
  CHECK(gdiff_stdout(base + " -r " + name0) == by_index);
  const std::string second = gdiff_stdout(base + " -r 1");
  REQUIRE_FALSE(second.empty());
  CHECK(second == gdiff_stdout(base + " -r " + name1));
  CHECK(second != by_index); // the unrelated second genome gives a different trace
  // Several sketches and no -r is ambiguous.
  CHECK(gdiff_stdout(base).empty());
}

TEST_CASE("bad options fail" * doctest::skip(!trace_cli_available()))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const std::string ok = "-l 400 --thresholds 0.02 --seq trace_q";
  REQUIRE_FALSE(gdiff_stdout(trace_args(fx, ok)).empty());

  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --seq trace_q")).empty());                        // no --thresholds
  CHECK(gdiff_stdout(trace_args(fx, "--thresholds 0.02 --seq trace_q")).empty());             // no -l
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0 --seq trace_q")).empty());
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.5 --seq trace_q")).empty());
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.1 0.1 --seq trace_q")).empty());
  const std::string close = gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.1234561 0.1234562 --region 1 100 --seq trace_q"));
  CHECK(close.find("C_0.1234561\tC_0.1234562") != std::string::npos);
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09 --seq trace_q")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " -b 17")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " --hdist-th 8")).empty());
  CHECK_FALSE(gdiff_stdout(trace_args(fx, ok + " --region 10 100")).empty()); // fine with --seq
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.02 --region 10 100")).empty()); // --region needs --seq
  CHECK(gdiff_stdout(trace_args(fx, ok + " --region 100 10")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " --region 0 10")).empty());
  CHECK(gdiff_stdout(trace_args(fx, "-l 400 --thresholds 0.02 --seq no_such_seq")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " -r 5")).empty());
  CHECK(gdiff_stdout(trace_args(fx, ok + " -r no_such_sketch")).empty());
}

TEST_CASE("trace is hidden from the top-level help" * doctest::skip(!trace_cli_available()))
{
  const std::string help = gdiff_stdout("--help");
  REQUIRE_FALSE(help.empty());
  CHECK(help.find("SUBCOMMANDS") != std::string::npos);
  CHECK(help.find("trace") == std::string::npos);
}

TEST_CASE("gtrace.sh renders a trace" * doctest::skip(!trace_cli_available() || !gnuplot_available() ||
                                                      !fs::exists("test/trace/gtrace.sh")))
{
  const fixture_t& fx = fixture();
  REQUIRE(fx.ok);
  const fs::path tsv = test_util::path("gtrace_in.tsv");
  REQUIRE(run_gdiff(trace_args(fx, "-l 400 -b 4 --thresholds 0.02 0.2 --seq trace_q"), tsv));

  const fs::path png = test_util::path("gtrace_a.png");
  const std::string quiet = " >/dev/null 2>&1";
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() +
                       " --panels dist,deriv,sderiv,counts" + quiet).c_str()) == 0);
  CHECK(fs::file_size(png) > 1000);

  // The piped form, and running gdiff itself after `--`.
  const fs::path svg = test_util::path("gtrace_b.svg");
  REQUIRE(std::system(("test/trace/gtrace.sh -o " + svg.string() + " < " + tsv.string() + quiet).c_str()) == 0);
  CHECK(fs::file_size(svg) > 1000);
  const fs::path png2 = test_util::path("gtrace_c.png");
  REQUIRE(std::system(("test/trace/gtrace.sh -o " + png2.string() + " --gdiff ./gdiff -- " + fx.query.string() + " " +
                       fx.ref.string() + " -l 400 -b 4 --thresholds 0.02 0.2 --seq trace_q" + quiet).c_str()) == 0);
  CHECK(fs::file_size(png2) > 1000);

  // PNG is rendered at --scale times the logical size (width 1400 by default, doubled), PDF is vector.
  const auto png_width = [](const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    unsigned char hdr[24] = {};
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    return (static_cast<uint32_t>(hdr[16]) << 24) | (static_cast<uint32_t>(hdr[17]) << 16) |
           (static_cast<uint32_t>(hdr[18]) << 8) | static_cast<uint32_t>(hdr[19]);
  };
  CHECK(png_width(png) == 2800);
  const fs::path png1 = test_util::path("gtrace_d.png");
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png1.string() + " --scale 1 --font 16" + quiet).c_str()) == 0);
  CHECK(png_width(png1) == 1400);
  const fs::path pdf = test_util::path("gtrace_e.pdf");
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + pdf.string() + quiet).c_str()) == 0);
  std::ifstream pdf_in(pdf, std::ios::binary);
  std::string pdf_magic(4, '\0');
  pdf_in.read(pdf_magic.data(), 4);
  CHECK(pdf_magic == "%PDF");

  // Symlog derivative axes: the rebased C and S start at 0 and go negative, which a plain log cannot draw.
  const fs::path sym = test_util::path("gtrace_f.png");
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + sym.string() +
                       " --scale 1 --deriv-scale symlog --panels deriv,sderiv" + quiet).c_str()) == 0);
  CHECK(fs::file_size(sym) > 1000);
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + sym.string() +
                       " --scale 1 --deriv-scale symlog --linthresh 5e3 --lanes 2" + quiet).c_str()) == 0);

  // --region, in bp or kb, gives the same plot whether gtrace.sh filters a full table or has gdiff compute
  // only the region; it needs --seq and a valid range.
  const fs::path zoom_a = test_util::path("gtrace_g.png");
  const fs::path zoom_b = test_util::path("gtrace_h.png");
  const fs::path zoom_c = test_util::path("gtrace_i.png");
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + zoom_a.string() +
                       " --scale 1 --seq trace_q --region 50kb 52kb" + quiet).c_str()) == 0);
  REQUIRE(std::system(("test/trace/gtrace.sh -o " + zoom_b.string() + " --scale 1 --seq trace_q --region 50000-52000 --gdiff ./gdiff -- " +
                       fx.query.string() + " " + fx.ref.string() + " -l 400 -b 4 --thresholds 0.02 0.2" + quiet).c_str()) == 0);
  REQUIRE(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + zoom_c.string() +
                       " --scale 1 --seq trace_q --region 50.0kb-52kb" + quiet).c_str()) == 0);
  CHECK(fs::file_size(zoom_a) > 1000);
  CHECK(test_util::read_file(zoom_a) == test_util::read_file(zoom_b));
  CHECK(test_util::read_file(zoom_a) == test_util::read_file(zoom_c));
  const std::string gtrace_in = "test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string();
  CHECK(std::system((gtrace_in + " --region 50kb 52kb" + quiet).c_str()) != 0);                       // no --seq
  CHECK(std::system((gtrace_in + " --seq trace_q --region 52kb 50kb" + quiet).c_str()) != 0);       // START > END
  CHECK(std::system((gtrace_in + " --seq trace_q --region 1.2345kb 3kb" + quiet).c_str()) != 0);    // not whole bp
  CHECK(std::system((gtrace_in + " --seq trace_q --region 50kb" + quiet).c_str()) != 0);            // END missing
  CHECK(std::system((gtrace_in + " --seq trace_q --region 900kb 950kb" + quiet).c_str()) != 0);     // outside the table

  // Unknown sequences and panels, and bad scale, font or symlog values, are refused.
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --deriv-scale log" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --linthresh 0" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --linthresh x" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --seq nope" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --panels nope" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --scale 0" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --scale big" + quiet).c_str()) != 0);
  CHECK(std::system(("test/trace/gtrace.sh -i " + tsv.string() + " -o " + png.string() + " --font 2" + quiet).c_str()) != 0);
}

} // TEST_SUITE
