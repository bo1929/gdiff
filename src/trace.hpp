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

class TraceSC
{
public:
  struct trace_opts
  {
    uint64_t tau = 0;
    uint64_t bin_shift = 3;
    uint32_t hdist_th = 3;
    vec<double> thresholds_v;
  };

  explicit TraceSC(CLI::App& sc);
  bool validate_configuration();
  void trace();

private:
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
  str reference;
  str seq_name;
  vec<str> region_text_v;
  vec<uint64_t> region_v;
  vec<double> thresholds_sorted_v;
  vec<str> lane_labels_v;
  trace_opts opts;
};

#endif
