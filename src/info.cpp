#include "info.hpp"

#include "utils.hpp"
#include "container.hpp"
#include "msg.hpp"
#include "sketch.hpp"

#include <ctime>
#include <iomanip>
#include <iostream>

namespace {

  constexpr int info_label_width = 30;

  template<typename T>
  void print_kv(std::ostream& os, const str& label, const T& value)
  {
    os << std::left << std::setw(info_label_width) << label << value << '\n';
  }

  void print_sketch_info(std::ostream& os, const Container& file, uint32_t i)
  {
    const Sketch sk = file.open(i, SketchLoad::All);
    std::time_t ts = static_cast<std::time_t>(sk.get_timestamp());
    str ts_str = std::ctime(&ts);
    if (!ts_str.empty() && ts_str.back() == '\n') ts_str.pop_back();

    os << "\n[Sketch " << (i + 1) << "/" << file.size() << "]\n";
    print_kv(os, "  Name:", sk.get_rname());
    print_kv(os, "  Date:", ts_str);
    print_kv(os, "  Genome length:", sk.get_ntotal_bp());
    print_kv(os, "  # of valid bases:", sk.get_nvalid_bp());
    print_kv(os, "  # of retained k-mers:", sk.get_nkmers());
    print_kv(os, "  Cardinality:", sk.get_card());
    print_kv(os, "  Rho:", sk.get_rho());
    if (!sk.get_spurious_v().empty()) {
      uint64_t sp_total = 0;
      for (uint64_t c : sk.get_spurious_v())
        sp_total += c;
      print_kv(os, "  Spurious survey:", concat_msg(sp_total, " k-mers"));
    }
    print_kv(os, "  Nonempty buckets:", sk.get_buckets().get_nnonempty());
    print_kv(os, "  Windows:", sk.get_windows().wins_v.size());
    const scentry& e = file.get_entry(i);
    print_kv(os, "  Bucket bytes:", e.buckets_len);
    print_kv(os, "  Window bytes:", e.windows_len);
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
  set_output_precision(os);
  write_provenance(os);

  print_kv(os, "File:", sketch_path.string());
  print_kv(os, "Sketches:", file.size());
  print_kv(os, "k (mer length):", static_cast<int>(cfg.k));
  print_kv(os, "w (minimizer window length):", static_cast<int>(cfg.w));
  print_kv(os, "h (# of LSH positions):", static_cast<int>(cfg.h));
  print_kv(os, "canonical:", cfg.canonical ? "true" : "false");
  print_kv(os, "nrows:", cfg.nrows);
  print_kv(os, "frac:", cfg.frac);
  print_kv(os, "-l (window length):", cfg.tau);
  print_kv(os, "--sample-size:", cfg.sample_size);
  print_kv(os, "--keep-seq:", cfg.keep_seq ? "true" : "false");
  print_kv(os, "seed:", cfg.seed);

  for (uint32_t i = 0; i < file.size(); ++i)
    print_sketch_info(os, file, i);
}

InfoSC::InfoSC(CLI::App& sc)
{
  sc.add_option("container,-i,--sketch-path", sketch_path, "Container to inspect")->required()->check(CLI::ExistingFile);
  sc.add_option("-o,--output,--output-path", output_path, "Write output to <path> (use - for stdout) [stdout]");
}
