#include "doctest/doctest.h"

#include "detect.hpp"
#include "test_util.hpp"
#include "windows.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

static query_scan_t make_scan(const LLH<double>& llh, uint64_t enmers, bool canonical, uint64_t close_bins = 20)
{
  const uint64_t nbins = ceil_bins(enmers, 0);
  query_scan_t scan(llh, nbins, canonical, enmers);
  for (uint64_t i = 0; i < nbins; ++i) {
    const bool close = i < close_bins;
    scan.fw.aggregate_mer(close ? 0 : 4, i);
    scan.fw.aggregate_mer(close ? 1 : 4, i);
    if (scan.rc) {
      scan.rc->aggregate_mer(close ? 0 : 4, i);
      scan.rc->aggregate_mer(close ? 1 : 4, i);
    }
  }
  scan.finalize();
  return scan;
}

TEST_SUITE("detect thresholds")
{

  TEST_CASE("the automatic grid is evenly spaced in asin(sqrt(d))")
  {
    detect_opts opts;
    opts.nprobes = 4;
    const double d_floor = 0.01;
    const double d_ceiling = 0.4;
    const double d_seq = 0.3;
    const vec<probe_t> thresholds_v = make_thresholds(opts, d_floor, d_ceiling, d_seq, nanx());

    const auto at = [&](double boundary, uint32_t j) {
      const double u_boundary = std::asin(std::sqrt(boundary));
      const double u_seq = std::asin(std::sqrt(d_seq));
      const double u = u_boundary + ((u_seq - u_boundary) * (static_cast<double>(j) / (opts.nprobes + 1.0)));
      return std::sin(u) * std::sin(u);
    };
    vec<double> low_v;
    vec<double> high_v;
    for (const probe_t& thr : thresholds_v) {
      CHECK_FALSE(thr.rc);
      (thr.side == side_t::low ? low_v : high_v).push_back(thr.distance);
    }
    REQUIRE(low_v.size() == 4);
    REQUIRE(high_v.size() == 4);
    for (uint32_t j = 1; j <= 4; ++j) {
      CHECK(low_v[j - 1] == doctest::Approx(at(d_floor, j)));
      CHECK(high_v[j - 1] == doctest::Approx(at(d_ceiling, j)));
    }
    CHECK(low_v.front() < low_v.back());
    CHECK(high_v.front() > high_v.back());
    CHECK(low_v.back() < d_seq);
    CHECK(high_v.back() > d_seq);
  }

  TEST_CASE("the worse strand gets low-side probes only")
  {
    detect_opts opts;
    opts.nprobes = 4;
    const vec<probe_t> thresholds_v = make_thresholds(opts, 0.01, 0.4, 0.2, 0.3);

    size_t fw_low = 0;
    size_t fw_high = 0;
    size_t rc_low = 0;
    size_t rc_high = 0;
    for (const probe_t& thr : thresholds_v) {
      if (thr.rc) {
        (thr.side == side_t::low ? rc_low : rc_high) += 1;
      } else {
        (thr.side == side_t::low ? fw_low : fw_high) += 1;
      }
    }
    CHECK(fw_low == 4);
    CHECK(fw_high == 4);
    CHECK(rc_low == 4);
    CHECK(rc_high == 0);
  }

  TEST_CASE("threshold zero maps to the floor plus epsilon")
  {
    detect_opts opts;
    opts.thresholds_v = {0.0};
    const double d_floor = 0.01;
    const double d_seq = 0.3;
    const vec<probe_t> thresholds_v = make_thresholds(opts, d_floor, 0.4, d_seq, nanx());

    REQUIRE(thresholds_v.size() == 1);
    CHECK(thresholds_v[0].distance > d_floor);
    CHECK(thresholds_v[0].distance < d_floor + 1e-9);
    CHECK(thresholds_v[0].side == side_t::low);
    CHECK(thresholds_v[0].exact);
    CHECK_FALSE(thresholds_v[0].rc);
  }

  TEST_CASE("explicit high thresholds are skipped for the worse strand")
  {
    detect_opts opts;
    opts.thresholds_v = {0.1, 0.35};
    const vec<probe_t> thresholds_v = make_thresholds(opts, 0.01, 0.4, 0.2, 0.3);

    size_t fw_high = 0;
    size_t rc_high = 0;
    for (const probe_t& thr : thresholds_v) {
      if (thr.side != side_t::high) continue;
      if (thr.rc) {
        ++rc_high;
      } else {
        ++fw_high;
      }
    }
    CHECK(fw_high == 1);
    CHECK(rc_high == 0);
  }

  TEST_CASE("nprobes sets how many automatic thresholds each side gets")
  {
    detect_opts opts;
    opts.nprobes = 2;
    const vec<probe_t> two_v = make_thresholds(opts, 0.01, 0.4, 0.3, nanx());
    size_t low = 0;
    size_t high = 0;
    for (const probe_t& thr : two_v)
      ++(thr.side == side_t::low ? low : high);
    CHECK(low == 2);
    CHECK(high == 2);

    opts.nprobes = 6;
    const vec<probe_t> six_v = make_thresholds(opts, 0.01, 0.4, 0.3, nanx());
    low = 0;
    high = 0;
    for (const probe_t& thr : six_v)
      ++(thr.side == side_t::low ? low : high);
    CHECK(low == 6);
    CHECK(high == 6);
  }

  TEST_CASE("a side whose boundary is on the wrong side of d_seq is absent")
  {
    detect_opts opts;
    opts.nprobes = 4;
    const vec<probe_t> near_floor_v = make_thresholds(opts, 0.01, 0.4, 0.005, nanx());
    size_t low = 0;
    for (const probe_t& thr : near_floor_v)
      if (thr.side == side_t::low) ++low;
    CHECK(low == 0);
    CHECK(near_floor_v.size() == 4);

    const vec<probe_t> near_ceiling_v = make_thresholds(opts, 0.01, 0.4, 0.45, nanx());
    size_t high = 0;
    for (const probe_t& thr : near_ceiling_v)
      if (thr.side == side_t::high) ++high;
    CHECK(high == 0);
    CHECK(near_ceiling_v.size() == 4);
  }

  TEST_CASE("side_eps drops degenerate sides and probe_eps merges near-identical probes")
  {
    detect_opts opts;
    opts.nprobes = 4;

    // A side whose boundary is within side_eps of d_seq has no range left.
    const vec<probe_t> near_floor = make_thresholds(opts, 0.1, 0.4, 0.1 + 1e-6, nanx());
    size_t low = 0;
    for (const probe_t& thr : near_floor)
      if (thr.side == side_t::low) ++low;
    CHECK(low == 0);
    CHECK(near_floor.size() == 4); // the high side is unaffected

    const vec<probe_t> near_ceiling = make_thresholds(opts, 0.1, 0.4, 0.4 - 1e-6, nanx());
    size_t high = 0;
    for (const probe_t& thr : near_ceiling)
      if (thr.side == side_t::high) ++high;
    CHECK(high == 0);
    CHECK(near_ceiling.size() == 4); // the low side is unaffected

    // A span inside side_eps drops the side; 2e-3 collapses the low probes onto two; 6e-3
    // keeps all four.
    const auto low_count = [&](double d_seq) {
      size_t n = 0;
      for (const probe_t& thr : make_thresholds(opts, 0.1, 0.4, d_seq, nanx()))
        if (thr.side == side_t::low) ++n;
      return n;
    };
    CHECK(low_count(0.1 + 5e-4) == 0);
    CHECK(low_count(0.1 + 2e-3) == 2);
    CHECK(low_count(0.1 + 6e-3) == 4);
  }

  TEST_CASE("explicit thresholds are assigned per strand")
  {
    detect_opts opts;
    opts.thresholds_v = {0.1, 0.3};
    const vec<probe_t> thresholds_v = make_thresholds(opts, 0.01, 0.4, nanx(), 0.2);
    REQUIRE(thresholds_v.size() == 2);
    CHECK(thresholds_v[0].rc);
    CHECK(thresholds_v[0].distance == doctest::Approx(0.1));
    CHECK(thresholds_v[0].side == side_t::low);
    CHECK(thresholds_v[1].rc);
    CHECK(thresholds_v[1].distance == doctest::Approx(0.3));
    CHECK(thresholds_v[1].side == side_t::high);

    detect_opts equal_opts;
    equal_opts.thresholds_v = {0.2};
    CHECK(make_thresholds(equal_opts, 0.01, 0.4, 0.2, 0.2).empty());
  }

} // TEST_SUITE

TEST_SUITE("detect intervals")
{

  TEST_CASE("every probe enumerates the whole sequence")
  {
    const LLH<double> llh(27, 11, 0.5, 3, 0.1);
    const double d_floor = min_estimable_distance(llh, 4);
    const double d_ceiling = max_estimable_distance(llh, 4);
    detect_opts opts;
    opts.tau = 4;
    opts.bin_shift = 0;
    opts.nprobes = 4;

    query_scan_t scan = make_scan(llh, 60, true, 5);
    const vec<probe_t> thresholds_v = make_thresholds(opts, d_floor, d_ceiling, scan.d_fw, nanx());
    const vec<detection_t> all_v = detect_intervals(scan, llh, opts, thresholds_v);
    REQUIRE_FALSE(all_v.empty());

    // No probe hides calls made by an earlier one, so a single-probe run is reproduced inside
    // the combined run.
    const auto contains = [&](const detection_t& needle) {
      for (const detection_t& d : all_v)
        if (d.bins == needle.bins && d.side == needle.side && d.rc == needle.rc && d.distance == needle.distance)
          return true;
      return false;
    };
    for (const probe_t& thr : thresholds_v) {
      const vec<detection_t> one_v = detect_intervals(scan, llh, opts, {thr});
      for (const detection_t& d : one_v)
        CHECK(contains(d));
    }
  }

  TEST_CASE("default reporting keeps cores of at least -l inside their merged intervals")
  {
    const LLH<double> llh(27, 11, 0.5, 3, 0.1);
    const double d_floor = min_estimable_distance(llh, 4);
    const double d_ceiling = max_estimable_distance(llh, 4);
    detect_opts opts;
    opts.tau = 4;
    opts.bin_shift = 0;
    opts.nprobes = 4;

    query_scan_t scan = make_scan(llh, 60, true, 5);
    const vec<probe_t> thresholds_v = make_thresholds(opts, d_floor, d_ceiling, scan.d_fw, nanx());
    const uint64_t tau_eff = ceil_bins(opts.tau, opts.bin_shift);

    opts.flanking = false;
    const vec<detection_t> core_v = detect_intervals(scan, llh, opts, thresholds_v);
    opts.flanking = true;
    const vec<detection_t> flank_v = detect_intervals(scan, llh, opts, thresholds_v);
    REQUIRE_FALSE(core_v.empty());
    REQUIRE_FALSE(flank_v.empty());
    CHECK(core_v.size() <= flank_v.size());

    for (const detection_t& d : core_v) {
      CHECK(d.core.a >= d.bins.a);
      CHECK(d.core.b <= d.bins.b);
      CHECK(d.core.b - d.core.a >= tau_eff);
    }
    for (const detection_t& d : flank_v) {
      CHECK(d.core == d.bins);
      CHECK(d.core.b - d.core.a >= tau_eff);
    }
  }

} // TEST_SUITE

TEST_SUITE("window model")
{

  TEST_CASE("tails are one sided around each hurdle and a rejected fit stays unavailable")
  {
    bmodel_t model;
    vec<double> sample_v;
    for (int i = 0; i < 20; ++i)
      sample_v.push_back(0.01);
    for (int i = 0; i < 60; ++i)
      sample_v.push_back(0.02 + (0.003 * i));
    for (int i = 0; i < 20; ++i)
      sample_v.push_back(0.25);
    model.n = sample_v.size();
    model.nfinite = sample_v.size();
    model.fit(sample_v, 0.01, 0.25, 50);
    REQUIRE(model.ok);
    CHECK(model.p0 == doctest::Approx(0.2));
    CHECK(model.p1 == doctest::Approx(0.2));
    CHECK(model.nabove == 60);
    CHECK(model.tail(false, 0.0) == doctest::Approx(0.0));
    CHECK(model.tail(false, 0.01) == doctest::Approx(model.p0));
    CHECK(model.tail(true, 0.01) == doctest::Approx(1.0));
    CHECK(model.tail(true, 0.25) == doctest::Approx(model.p1));
    CHECK(model.tail(false, 0.25) == doctest::Approx(1.0));
    const double upper = model.tail(true, 0.2);
    CHECK(upper > 0.0);
    CHECK(upper < 0.5);
    CHECK(std::isnan(model.tail(false, nanx())));

    bmodel_t rejected;
    rejected.fit({0.2, 0.3}, 0.01, 0.35, 50);
    CHECK_FALSE(rejected.ok);
    CHECK(std::isnan(rejected.tail(false, 0.2)));
  }

} // TEST_SUITE

TEST_SUITE("detect CLI")
{

  static bool gdiff_cli_available() { return std::filesystem::exists("./gdiff"); }

  static std::filesystem::path write_sequence(const std::string& name, const std::string& seq)
  {
    const auto p = test_util::path(name + ".fa");
    std::ofstream out(p);
    out << '>' << name << '\n';
    for (size_t i = 0; i < seq.size(); i += 80)
      out << seq.substr(i, 80) << '\n';
    return p;
  }

  TEST_CASE("explicit thresholds still probe the rc strand when fw has no hits" * doctest::skip(!gdiff_cli_available()))
  {
    std::mt19937_64 rng(71);
    const char bases[] = "ACGT";
    const auto random_sequence = [&](size_t n) {
      std::string s;
      s.reserve(n);
      for (size_t i = 0; i < n; ++i)
        s += bases[rng() & 3];
      return s;
    };
    const std::string reference = random_sequence(30000);
    std::string query;
    query.reserve(reference.size());
    for (auto it = reference.rbegin(); it != reference.rend(); ++it) {
      switch (*it) {
        case 'A':
          query += 'T';
          break;
        case 'C':
          query += 'G';
          break;
        case 'G':
          query += 'C';
          break;
        default:
          query += 'A';
          break;
      }
    }
    query.replace(14000, 2000, random_sequence(2000));

    const auto ref_fa = write_sequence("detect_cli_ref", reference);
    const auto query_fa = write_sequence("detect_cli_query", query);
    const auto sketch = test_util::path("detect_cli_ref.gs");
    const std::string sketch_cmd = "./gdiff sketch --no-canonical -k 21 -w 21 -h 9 --frac 1.0 -l 0 " + ref_fa.string() +
                                   " -o " + sketch.string() + " >/dev/null 2>&1";
    REQUIRE(std::system(sketch_cmd.c_str()) == 0);

    const auto out = test_util::path("detect_cli.tsv");
    const std::string detect_cmd = "./gdiff detect -l 500 --hdist-th 3 --sample-size 100 --thresholds 0.2 --tail-prob 1 " +
                                   query_fa.string() + " " + sketch.string() + " > " + out.string() + " 2>/dev/null";
    REQUIRE(std::system(detect_cmd.c_str()) == 0);

    std::ifstream in(out);
    std::string line;
    bool header_seen = false;
    size_t rows = 0;
    size_t rc_rows = 0;
    size_t closer_rows = 0;
    size_t high_rows = 0;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      if (!header_seen) {
        CHECK(line == "seq\tstart\tend\tL\tstrand\tC\treference\tthreshold\tside\td\td_seq\tp_tail");
        header_seen = true;
        continue;
      }
      std::vector<std::string> fields_v;
      size_t b = 0;
      while (b <= line.size()) {
        const size_t tab = line.find('\t', b);
        fields_v.push_back(line.substr(b, tab == std::string::npos ? std::string::npos : tab - b));
        if (tab == std::string::npos) break;
        b = tab + 1;
      }
      REQUIRE(fields_v.size() == 12);
      ++rows;
      if (fields_v[4] == "-") ++rc_rows;
      if (fields_v[5] == "1") ++closer_rows;
      if (fields_v[8] == "high") ++high_rows;
    }
    CHECK(header_seen);
    CHECK(rows > 0);
    CHECK(rc_rows == rows);
    CHECK(closer_rows == rows);
    CHECK(high_rows > 0);
  }

  TEST_CASE("default probes report both sides and honour the tail cutoff" * doctest::skip(!gdiff_cli_available()))
  {
    std::mt19937_64 rng(83);
    const char bases[] = "ACGT";
    const auto random_sequence = [&](size_t n) {
      std::string s;
      s.reserve(n);
      for (size_t i = 0; i < n; ++i)
        s += bases[rng() & 3];
      return s;
    };
    const std::string reference = random_sequence(40000);
    std::string query = reference;
    query.replace(12000, 3000, random_sequence(3000));

    const auto ref_fa = write_sequence("detect_probe_ref", reference);
    const auto query_fa = write_sequence("detect_probe_query", query);
    const auto sketch = test_util::path("detect_probe_ref.gs");
    const std::string sketch_cmd = "./gdiff sketch -k 21 -w 21 -h 9 --frac 1.0 -l 0 " + ref_fa.string() + " -o " +
                                   sketch.string() + " >/dev/null 2>&1";
    REQUIRE(std::system(sketch_cmd.c_str()) == 0);

    const auto parse_rows = [](const std::filesystem::path& path) {
      std::ifstream in(path);
      std::string line;
      std::vector<std::vector<std::string>> rows;
      bool header_seen = false;
      while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (!header_seen) {
          header_seen = true;
          continue;
        }
        std::vector<std::string> fields_v;
        size_t b = 0;
        while (b <= line.size()) {
          const size_t tab = line.find('\t', b);
          fields_v.push_back(line.substr(b, tab == std::string::npos ? std::string::npos : tab - b));
          if (tab == std::string::npos) break;
          b = tab + 1;
        }
        rows.push_back(std::move(fields_v));
      }
      return rows;
    };

    const auto all_path = test_util::path("detect_probe_all.tsv");
    const std::string all_cmd = "./gdiff detect -l 500 --hdist-th 3 --sample-size 100 --tail-prob 1 " +
                                query_fa.string() + " " + sketch.string() + " > " + all_path.string() + " 2>/dev/null";
    REQUIRE(std::system(all_cmd.c_str()) == 0);
    const auto all_rows = parse_rows(all_path);
    REQUIRE_FALSE(all_rows.empty());

    size_t low_rows = 0;
    size_t high_rows = 0;
    for (const auto& fields_v : all_rows) {
      REQUIRE(fields_v.size() == 10);
      CHECK((fields_v[6] == "low" || fields_v[6] == "high"));
      const double threshold = std::stod(fields_v[5]);
      CHECK(threshold > 0.0);
      CHECK(threshold < 0.5);
      if (fields_v[6] == "low")
        ++low_rows;
      else
        ++high_rows;
    }
    CHECK(low_rows > 0);
    CHECK(high_rows > 0);

    const auto filtered_path = test_util::path("detect_probe_default.tsv");
    const std::string filtered_cmd = "./gdiff detect -l 500 --hdist-th 3 --sample-size 100 " + query_fa.string() + " " +
                                     sketch.string() + " > " + filtered_path.string() + " 2>/dev/null";
    REQUIRE(std::system(filtered_cmd.c_str()) == 0);
    const auto filtered_rows = parse_rows(filtered_path);
    CHECK(filtered_rows.size() <= all_rows.size());
    for (const auto& fields_v : filtered_rows) {
      REQUIRE(fields_v.size() == 10);
      if (fields_v[9] == "NA") continue;
      CHECK(std::stod(fields_v[9]) <= 0.05);
    }

    CHECK(std::system(("./gdiff detect --probes 1 -l 500 " + query_fa.string() + " " + sketch.string() +
                       " >/dev/null 2>&1")
                        .c_str()) != 0);
    CHECK(std::system(("./gdiff detect --tail-prob 0 -l 500 " + query_fa.string() + " " + sketch.string() +
                       " >/dev/null 2>&1")
                        .c_str()) != 0);
    CHECK(std::system(("./gdiff detect --thresholds 0.2 0.2 -l 500 " + query_fa.string() + " " + sketch.string() +
                       " >/dev/null 2>&1")
                        .c_str()) != 0);
  }

} // TEST_SUITE
