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

class TraceSC
{
public:
  explicit TraceSC(CLI::App& sc);
  void trace();

private:
  struct strand_view_t
  {
    const IntExt<cmlane_t>& ext;
    bool is_rc;
    char strand;
    double d_seq;
  };

  bool validate_configuration();
  void write_header(std::ostream& os, bool canonical) const;
  void trace_sequence(const qseq_t& query, const Sketch& sketch, const LLH<cmlane_t>& llhf, ThreadPool& pool);
  void write_per_strand(const qseq_t& query,
                        const Sketch& sketch,
                        const LLH<cmlane_t>& llhf,
                        const strand_view_t& view,
                        uint64_t enmers,
                        ThreadPool& pool) const;

  std::filesystem::path query_path;
  std::filesystem::path sketch_path;
  uint64_t tau = 0;
  uint64_t bin_shift = 3;
  uint32_t hdist_th = 0;
  vec<double> thresholds_v;
};

#endif
