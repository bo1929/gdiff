#ifndef _TRACE_HPP
#define _TRACE_HPP

#include "CLI11.hpp"
#include "container.hpp"
#include "intext.hpp"
#include "llh.hpp"
#include "rqseq.hpp"
#include "sketch.hpp"
#include "tpool.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>

// Debugging view of one query against one reference: a plain per-bin table (match counts, rolling
// distance, derivative prefix sums) meant to be piped into a plotting script. Hidden from --help.
// It scans with the same building blocks as `map` (scan_mers_range, LLH, IntExt) but has its own
// options and defaults, does no background sampling and calls no intervals.
class TraceSC
{
public:
  struct trace_opts
  {
    uint64_t tau = 0;         // rolling-distance window in k-mers (-l, required)
    uint64_t bin_shift = 3;   // bin width as a power of two (-b)
    uint32_t hdist_th = 3;    // max Hamming distance for a k-mer to match (--hdist-th)
    vec<double> thresholds_v; // one derivative lane per distance (--thresholds, required)
  };

  explicit TraceSC(CLI::App& sc);
  bool validate_configuration();
  void trace();

private:
  // What one (sequence, strand) needs to be written.
  struct strand_view_t
  {
    const IntExt<cmlane_t>& ext;
    bool is_rc;
    char strand;
    double d_seq;
  };

  uint32_t resolve_reference(const Container& file) const;
  void write_header(std::ostream& os, bool canonical) const;
  void trace_sequence(const qseq_t& query, const Sketch& sketch, const LLH<cmlane_t>& llhf, ThreadPool& pool);
  void write_strand(const qseq_t& query,
                    const Sketch& sketch,
                    const LLH<cmlane_t>& llhf,
                    const strand_view_t& view,
                    uint64_t enmers,
                    uint64_t row_lo,
                    uint64_t row_hi,
                    ThreadPool& pool) const;

  std::filesystem::path query_path;
  std::filesystem::path sketch_path;
  std::filesystem::path output_path;
  std::ofstream output_file;
  std::ostream* output_stream = &std::cout;
  str reference;          // -r: sketch name or 0-based index
  str seq_name;           // --seq: restrict to this query sequence
  vec<str> region_text_v; // --region as typed: bp, or a number with a k/kb/m/mb suffix
  vec<uint64_t> region_v; // --region parsed: 1-based inclusive bp (start, end)
  vec<double> thresholds_sorted_v;
  vec<str> lane_labels_v; // header suffix of each lane, e.g. "0.02"
  trace_opts opts;
};

#endif
