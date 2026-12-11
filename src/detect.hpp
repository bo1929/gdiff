#ifndef _DETECT_HPP
#define _DETECT_HPP

#include "CLI11.hpp"
#include "distance.hpp"
#include "intext.hpp"
#include "types.hpp"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>

inline constexpr uint32_t max_probes = 16;

struct detect_opts
{
  uint32_t hdist_th = 3;
  uint64_t tau = 1;
  uint64_t bin_shift = 3;
  double chisq = 33.00051;
  uint64_t sample_size = 1000;
  uint32_t nprobes = 4;
  double probe_stretch = 1.25;
  double tail_prob = 0.05;
  bool independent_levels = false;
  bool core = false; // Replace each merged interval with its core (largest derivative drop).
  vec<double> thresholds_v;
};

enum class side
{
  low,
  high
};

struct probe_t
{
  double distance = nanx();
  bool rc = false;
  side side = side::low;
  bool exact = false;
};

struct detection_t
{
  size_t qix = 0;
  char strand = '.';
  interval_t bins{0, 0};
  interval_t core{0, 0};
  side side = side::low;
  bool rc = false;
  double distance = nanx();
  double d = nanx();
  double d_seq = nanx();
};

struct query_scan_t
{
  IntExt<double> fw;
  std::optional<IntExt<double>> rc;
  double d_fw = nanx();
  double d_rc = nanx();
  uint64_t enmers = 0;

  query_scan_t(const LLH<double>& llh, uint64_t nbins, bool canonical, uint64_t enmers);
  void finalize();
};

struct bmodel_t
{
  bool ok = false;
  double shape = nanx();
  double scale = nanx();
  double p0 = 0.0;
  double p1 = 0.0;
  double d_floor = nanx();
  double d_ceiling = nanx();
  uint64_t n = 0;
  uint64_t nfinite = 0;
  uint64_t nabove = 0;
  uint64_t nmiss = 0;
  uint64_t nempty = 0;
  uint64_t ninvalid = 0;

  void fit(vec<double> finite_v, double d_floor, double d_ceiling, size_t min_above);
  [[nodiscard]] double tail(bool high, double d) const;
};

vec<probe_t> make_thresholds(const detect_opts& opts, double d_floor, double d_ceiling, double d_fw, double d_rc);

query_scan_t
scan_query(const Sketch& sketch, const LLH<double>& llh, const char* seq, uint64_t enmers, const detect_opts& opts);

vec<detection_t>
detect_intervals(query_scan_t& scan, const LLH<double>& llh, const detect_opts& opts, const vec<probe_t>& thresholds_v);

class DetectSC
{
public:
  explicit DetectSC(CLI::App& sc);
  bool validate_configuration();
  void detect();

private:
  str query_path;
  std::filesystem::path sketch_path;
  std::filesystem::path output_path;
  std::ofstream output_file;
  std::ostream* output_stream = &std::cout;
  detect_opts params;
};

#endif
