#include "info.hpp"

#include "utils.hpp"
#include "container.hpp"
#include "msg.hpp"
#include "sketch.hpp"

#include <ctime>
#include <iostream>

namespace {

  void print_sketch_info(std::ostream& os, const Container& file, uint32_t i)
  {
    const Sketch sk = file.open(i, SketchLoad::All);
    std::time_t ts = static_cast<std::time_t>(sk.get_timestamp());
    str ts_str = std::ctime(&ts);
    if (!ts_str.empty() && ts_str.back() == '\n') ts_str.pop_back();

    os << "\n[Sketch " << (i + 1) << "/" << file.size() << "]\n";
    os << "  Name:             " << sk.get_rname() << "\n";
    os << "  Date:             " << ts_str << "\n";
    os << "  Genome length:    " << sk.get_ntotal_bp() << "\n";
    os << "  # of valid bases:      " << sk.get_nvalid_bp() << "\n";
    os << "  # of valid k-mers:           " << sk.get_nkmers() << "\n";
    os << "  Cardinality:              " << sk.get_card() << "\n";
    os << "  Rho:              " << sk.get_rho() << "\n";
    if (!sk.get_spurious_v().empty()) {
      uint64_t sp_total = 0;
      for (uint64_t c : sk.get_spurious_v())
        sp_total += c;
      os << "  Spurious survey:  " << sp_total << " k-mers\n";
    }
    os << "  Nonempty buckets: " << sk.get_buckets().get_nnonempty() << "\n";
    os << "  Windows:          " << sk.get_windows().wins_v.size() << "\n";
    const scentry& e = file.get_entry(i);
    os << "  Bucket bytes:     " << e.buckets_len << "\n";
    os << "  Window bytes:     " << e.windows_len << "\n";
  }

} // namespace

void InfoSC::info()
{
  if (!check_input_type(sketch_path, input_type::container, "Input")) exit_failure();

  const Container file(sketch_path);
  const sketch_config_t& cfg = file.get_config();
  std::ofstream output_file;
  std::ostream* output_stream = &std::cout;
  open_output(output_file, output_path, output_stream);
  std::ostream& os = *output_stream;
  write_provenance(os);

  os << "File:               " << sketch_path.string() << "\n";
  os << "Sketches:           " << file.size() << "\n";
  os << "k (mer len):        " << static_cast<int>(cfg.k) << "\n";
  os << "w (win len):        " << static_cast<int>(cfg.w) << "\n";
  os << "h (LSH pos):        " << static_cast<int>(cfg.h) << "\n";
  os << "canonical:          " << (cfg.canonical ? "true" : "false") << "\n";
  os << "nrows:              " << cfg.nrows << "\n";
  os << "frac:               " << cfg.frac << "\n";
  os << "-l (window len):    " << cfg.tau << "\n";
  os << "--sample-size:      " << cfg.sample_size << "\n";
  os << "--keep-seq:         " << (cfg.keep_seq ? "true" : "false") << "\n";
  os << "seed:               " << cfg.seed << "\n";

  for (uint32_t i = 0; i < file.size(); ++i)
    print_sketch_info(os, file, i);
}

InfoSC::InfoSC(CLI::App& sc)
{
  sc.add_option("container,-i,--sketch-path", sketch_path, "Container to inspect")->required()->check(CLI::ExistingFile);
  sc.add_option("-o,--output,--output-path", output_path, "Write output to <path> (use - for stdout) [stdout]");
}
