#include "utils.hpp"
#include "detect.hpp"
#include "dist.hpp"
#include "info.hpp"
#include "map.hpp"
#include "merge.hpp"
#include "msg.hpp"
#include "random.hpp"
#include "roll.hpp"
#include "sketch.hpp"
#include "trace.hpp"

#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>

static int run(int argc, char** argv)
{
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);

  CLI::App app{"gdiff"};
  auto& formatter = *app.get_formatter();
  formatter.column_width(52);
  formatter.long_option_alignment_ratio(0.125f);
  formatter.right_column_width(std::numeric_limits<std::size_t>::max());
  formatter.description_paragraph_width(std::numeric_limits<std::size_t>::max());
  app.set_help_flag("--help", "Print this help message and exit");
  app.set_version_flag("--version", gdiff_version, "Print the gdiff version and exit");
  app.footer(str("version: ") + gdiff_version);
  app.failure_message([](const CLI::App*, const CLI::Error& e) { return str(e.what()) + '\n'; });
  app.fallthrough();

  app.require_subcommand(1);
  app.add_option("-t,--num-threads", num_threads, "Worker threads per subcommand [1]");
  app.add_option("--seed", seed, "Random seed for LSH and other randomized steps [0]");
  app.add_flag("--verbose", verbose, "Show details and report progress");
  app.callback([&]() { init_thread_rng(0); });

  auto& sc_sketch = *app.add_subcommand("sketch", "Create sketches from FASTA/FASTQ files");
  auto& sc_dist = *app.add_subcommand("dist", "Summarize pairwise sequences distances");
  auto& sc_roll = *app.add_subcommand("roll", "Roll a window over queries and estimate per-window distances");
  auto& sc_map = *app.add_subcommand("map", "Map queries and extract distance-based patterns");
  auto& sc_detect = *app.add_subcommand("detect", "Detect regions that deviate from the background distance");
  auto& sc_info = *app.add_subcommand("info", "Show metadata for all sketches in a container");
  auto& sc_merge = *app.add_subcommand("merge", "Merge containers into a joint one");
  // A debugging aid for plots (see test/trace/), not part of the documented interface: hidden from --help.
  auto& sc_trace = *app.add_subcommand("trace", "Print per-bin scan statistics of queries against each sketch");
  sc_trace.group("");

  SketchSC gdiff_sketch(sc_sketch);
  MapSC gdiff_map(sc_map);
  DetectSC gdiff_detect(sc_detect);
  DistSC gdiff_dist(sc_dist);
  MergeSC gdiff_merge(sc_merge);
  InfoSC gdiff_info(sc_info);
  RollSC gdiff_roll(sc_roll);
  TraceSC gdiff_trace(sc_trace);

  if (argc == 1) {
    app.name(argv[0]);
    std::cout << app.help();
    return 0;
  }
  if (argc == 2) {
    if (const auto* subcommand = app.get_subcommand_no_throw(argv[1])) {
      std::cout << subcommand->help(argv[0]);
      return 0;
    }
  }

  CLI11_PARSE(app, argc, argv);
  invocation.clear();
  for (int i = 0; i < argc; ++i) {
    invocation += str(argv[i]) + " ";
  }
  if (!invocation.empty()) {
    invocation.pop_back();
  }

  auto get_running_time = [&](auto&& work) {
    const auto t0 = std::chrono::steady_clock::now();
    work();
    const std::chrono::duration<double> es = std::chrono::steady_clock::now() - t0;
    info_msg("Done in ", std::round(es.count() * 100.0) / 100.0, " s");
  };

  if (sc_sketch.parsed()) {
    write_provenance(std::cerr);
    gdiff_sketch.set_nrows();
    gdiff_sketch.set_lshf();
    get_running_time([&]() { gdiff_sketch.process(); });
  }

  if (sc_merge.parsed()) {
    write_provenance(std::cerr);
    get_running_time([&]() { gdiff_merge.merge(); });
  }

  if (sc_map.parsed()) get_running_time([&]() { gdiff_map.map(); });
  if (sc_detect.parsed()) get_running_time([&]() { gdiff_detect.detect(); });
  if (sc_dist.parsed()) get_running_time([&]() { gdiff_dist.dist(); });
  if (sc_info.parsed()) gdiff_info.info();
  if (sc_roll.parsed()) get_running_time([&]() { gdiff_roll.roll(); });
  if (sc_trace.parsed()) get_running_time([&]() { gdiff_trace.trace(); });

  return 0;
}

int main(int argc, char** argv)
{
  try {
    return run(argc, argv);
  } catch (const fatal_error& e) {
    error_msg(e.what());
  } catch (const std::exception& e) {
    error_msg("Unexpected failure: ", e.what());
  }
  return EXIT_FAILURE;
}
