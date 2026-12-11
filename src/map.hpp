#ifndef _MAP_HPP
#define _MAP_HPP

#include "CLI11.hpp"
#include "bgamma.hpp"
#include "intext.hpp"
#include "msg.hpp"
#include "rqseq.hpp"
#include "sketch.hpp"
#include "tpool.hpp"
#include "windows.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <optional>

// One map pass: thresholds, background sampling and the detection mode.
struct map_opts
{
  uint32_t hdist_th = 3;
  uint64_t tau = 1;
  uint64_t bin_shift = 3;
  double chisq = 33.00051;
  uint64_t sample_size = 1000;
  vec<double> levels_v;            // One to four tail probabilities pi (a lower and an upper threshold each).
  vec<double> thresholds_v;        // Explicit distance thresholds; when non-empty overrides levels.
  bool independent_levels = false; // Each lane enumerates its own; false makes each side in order of extremity.
  bool core = false;               // Replace each merged interval with its core (largest derivative drop).
};

// `--levels` budgets the lanes: two thresholds per level, so at most rwidth / 2 levels fit the
// register; the CLI caps the list at max_levels.
inline constexpr size_t max_levels = rwidth / 2;

// `--thresholds` places one lane per value, so at most rwidth thresholds fit the register.
inline constexpr size_t max_thresholds = rwidth;

// One scored background window: its source sequence, start and MLE distance.
struct sample_point_t
{
  uint64_t bix = 0;
  uint64_t start = 0;
  double d = nanx();
};

// Samples tau-long windows from the query sequences and scores them against one reference,
// producing that reference's empirical background null.
class BackgroundSampler
{
public:
  BackgroundSampler(const Sketch& sketch,
                    const vec<qseq_t>& batch_v,
                    uint64_t tau,
                    uint64_t bin_shift,
                    uint32_t hdist_th,
                    const vec<double>& spurious_f_v = {});

  // Draw at most `sample_size` windows across the whole batch and score them against the
  // reference. Returned in source order. Call once: the points are moved out.
  vec<sample_point_t> sample(uint64_t sample_size, ThreadPool& pool);

private:
  // A contiguous run of points drawn from one source sequence.
  struct batch_t
  {
    uint64_t bix = 0;
    uint64_t enmers = 0;
    uint64_t point0 = 0;
    uint64_t nsamples = 0;
  };

  void plan(uint64_t sample_size);
  void evaluate(ThreadPool& pool);

  const Sketch& sketch;
  const vec<qseq_t>& batch_v;
  bool sketch_canonical;
  uint32_t hdist_th;
  uint64_t tau;
  uint64_t bin_shift;
  uint64_t nwinmers;
  LLH<double> llhf;
  vec<sample_point_t> points_v;
  vec<batch_t> batches_v;
};

// A threshold that was asked for and not placed: the quantile that fell out of range (or the
// user's distance), the level pi that asked for it (NaN under --thresholds), its tail, and why.
struct lane_drop_t
{
  double distance = nanx();
  double pi = nanx();
  bool low = false;
  str reason;
};

struct threshold_t
{
  double distance;
  double pi = nanx();
};

struct level_result_t
{
  vec<threshold_t> thresholds_v;
  gamma_cfg_t gamma_cfg;
  vec<lane_drop_t> drops_v;
  str skip;
};

// The --levels threshold set from a sorted null sample. Each level pi gives a lower threshold at
// the pi quantile and an upper one at the 1 - pi quantile of the hurdle fit, with the pi that
// placed each distinct threshold (a repeated threshold keeps the smallest pi). Thresholds inside
// the floor spike, at the estimable floor or outside the distance domain are dropped and listed
// in the result. A rejected fit or an empty threshold set carries a skip reason.
level_result_t level_thresholds(const vec<double>& sample_v,
                                const vec<double>& levels_v,
                                size_t min_samples,
                                double d_floor = nanx(),
                                double d_ceiling = nanx());

// What the sampled windows say about one reference: the null sample, the hurdle fit and the
// thresholds placed from it. Filled once per reference, then read-only during the scan.
struct background_t
{
  vec<double> null_v; // sampled background distances, sorted
  gamma_cfg_t gamma_cfg;
  vec<threshold_t> thresholds_v; // sorted by distance, in lane order
  double d_null = nanx();        // median of the null sample (the background for delta and p_interval)
  double d_min = nanx();         // smallest null window (the d_min output column)
  double d_max = nanx();         // largest null window (the d_max output column)
  // MLE of an all-matching window: the search boundary, not an interior optimum.
  double d_floor = nanx();
  // MLE of the weakest detectable window: one hit at `hdist_th`, the rest misses.
  double d_ceiling = nanx();
};

struct record_t
{
  size_t bix;        // batch index of the source query
  interval_t seq_iv; // 1-based inclusive coordinates on query
  size_t th_ix;      // Index of the threshold lane that claimed the interval
  bool is_rc;
  char strand;                // Strand symbol relative to the closer strand of the query
  double d;                   // Interval MLE, NaN without hits
  double d_seq;               // Whole-query MLE on this strand
  double p_interval = nanx(); // chi-square p-value of the interval vs the sampled null center
  double q_interval = nanx(); // BH-adjusted p_interval, per strand
  double p_gamma = nanx();    // two-sided p-value from the fitted hurdle gamma
};

// Per-reference detection pass: null, thresholds, scan, intervals, significance.
class IntMap
{
  using llh_t = LLH<cmlane_t>;
  using ext_t = IntExt<cmlane_t>;

public:
  IntMap(const map_opts& opts, const Sketch& sketch, const vec<qseq_t>& batch_v);
  void map_sequences(std::ostream& sout, const str& rname, ThreadPool& pool);
  uint64_t get_nunmapped() const { return nunmapped; }

private:
  struct candidate_t
  {
    interval_t bins;
    interval_t core;
    size_t lane;
  };

  void build_null(ThreadPool& pool, const vec<double>& spurious_f_v);
  bool place_thresholds(std::ostream& sout, const str& rname);
  void scan_sequence(const llh_t& llhf, size_t bix, std::optional<ext_t>& forward, std::optional<ext_t>& rc);
  void select_intervals(ext_t& ext, uint64_t min_bins);
  void claim_intervals(ext_t& ext, uint64_t min_bins, bool high);
  void dedup_candidates(size_t first);
  void score_intervals(ext_t& ext, const llh_t& llhf, size_t bix, uint64_t enmers, bool is_rc, double d_seq, double d_diff);
  void report_skip(std::ostream& sout, const str& rname, const str& why) const;
  void report_lanes(std::ostream& sout, const str& rname, const vec<lane_drop_t>& drops_v) const;
  void warn_unresolvable_lanes(const str& rname) const;
  void report_null(const str& rname) const;
  void report_calls(std::ostream& sout, const str& rname) const;
  void write_call(std::ostream& sout, const str& rname, const record_t& r) const;

  const map_opts& opts;
  const Sketch& sketch;
  const vec<qseq_t>& batch_v;
  const uint32_t k;
  const bool sketch_canonical;
  background_t bg;
  vec<candidate_t> candidates_v;
  vec<record_t> records_v;
  uint64_t nunmapped = 0;
};

class MapSC
{
public:
  explicit MapSC(CLI::App& sc);
  void map();
  bool validate_configuration();

private:
  str query_path;
  std::filesystem::path sketch_path;
  std::filesystem::path output_path;
  std::ofstream output_file;
  std::ostream* output_stream = &std::cout;
  map_opts params;
};

#endif
