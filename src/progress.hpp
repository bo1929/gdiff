#ifndef _PROGRESS_HPP
#define _PROGRESS_HPP

#include "msg.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <mutex>
#include <string>
#include <sys/ioctl.h>
#include <thread>
#include <unistd.h>
#include <utility>

// "1.23G": three significant digits with an SI suffix.
inline std::string si_count(uint64_t n)
{
  if (n < 1000) return std::to_string(n);
  static constexpr char suffix[] = "kMGTPE";
  double x = static_cast<double>(n);
  size_t i = 0;
  for (x /= 1000.0; x >= 999.5 && i + 1 < sizeof(suffix) - 1; x /= 1000.0)
    ++i;
  char buf[16];
  std::snprintf(buf, sizeof(buf), x < 9.995 ? "%.2f%c" : (x < 99.95 ? "%.1f%c" : "%.0f%c"), x, suffix[i]);
  return buf;
}

// "45s", "3m07s", "2h05m".
inline std::string hms(double secs)
{
  const auto s = static_cast<unsigned long long>(std::max(0.0, secs) + 0.5);
  char buf[32];
  if (s >= 3600)
    std::snprintf(buf, sizeof(buf), "%lluh%02llum", s / 3600, (s % 3600) / 60);
  else if (s >= 60)
    std::snprintf(buf, sizeof(buf), "%llum%02llus", s / 60, s % 60);
  else
    std::snprintf(buf, sizeof(buf), "%llus", s);
  return buf;
}

inline int stderr_columns() noexcept
{
  winsize ws{};
  if (ioctl(STDERR_FILENO, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 0) return ws.ws_col;
  return 80;
}

// A progress bar on stderr.
class ProgressBar
{
public:
  ProgressBar(std::string label, uint64_t total, std::string unit)
    : label(std::move(label))
    , unit(std::move(unit))
    , total(total)
    , interactive(stderr_is_tty())
    , start(clock::now())
  {
    if (interactive || verbose) drawer = std::thread([this]() { run(); });
  }

  ~ProgressBar()
  {
    if (std::uncaught_exceptions() > 0) {
      stop_drawer();
      close_progress_line();
    } else {
      finish();
    }
  }

  ProgressBar(const ProgressBar&) = delete;
  ProgressBar& operator=(const ProgressBar&) = delete;

  void add(uint64_t n) noexcept { done.fetch_add(n, std::memory_order_relaxed); }
  void set(uint64_t n) noexcept { done.store(n, std::memory_order_relaxed); }

  // Stop redrawing and leave the final state on its own line; later calls are no-ops.
  void finish()
  {
    if (!stop_drawer()) return;
    draw(true);
  }

private:
  using clock = std::chrono::steady_clock;
  static constexpr std::chrono::milliseconds period{250};
  // Widest stats text, e.g. "100.0%  12.3M/45.6M k-mers  ETA 12h34m", so the bar keeps its width.
  static constexpr int stats_reserve = 38;

  void run()
  {
    std::unique_lock<std::mutex> lock(mtx);
    while (!cv.wait_for(lock, period, [this]() { return stop; }))
      draw(false);
  }

  bool stop_drawer()
  {
    if (!drawer.joinable()) return false;
    {
      const std::lock_guard<std::mutex> lock(mtx);
      stop = true;
    }
    cv.notify_all();
    drawer.join();
    return true;
  }

  void draw(bool final)
  {
    const uint64_t ndone = std::min(done.load(std::memory_order_relaxed), total);
    const double frac = total == 0 ? 1.0 : static_cast<double>(ndone) / static_cast<double>(total);
    const double secs = std::chrono::duration<double>(clock::now() - start).count();

    char pct[16];
    std::snprintf(pct, sizeof(pct), "%5.1f%%", 100.0 * frac);
    std::string stats = concat_msg(pct, "  ", si_count(ndone), '/', si_count(total), ' ', unit);
    if (final)
      stats += "  in " + hms(secs);
    else if (ndone > 0 && secs >= 1.0)
      stats += "  ETA " + hms(secs * static_cast<double>(total - ndone) / static_cast<double>(ndone));

    if (!interactive) {
      const int tenth = static_cast<int>(frac * 10.0);
      if (!final && (tenth <= last_tenth || tenth >= 10)) return;
      last_tenth = tenth;
      const std::lock_guard<std::mutex> lock(stderr_mutex());
      close_progress_line_locked();
      std::cerr << label << ' ' << stats << std::endl;
      return;
    }

    const int room = stderr_columns() - static_cast<int>(label.size()) - 5 - stats_reserve;
    const int width = std::clamp(room, 10, 40);
    const int nfill = std::min(width, static_cast<int>(frac * width));
    const std::string line = label + " [" + std::string(static_cast<size_t>(nfill), '#') +
                             std::string(static_cast<size_t>(width - nfill), '-') + "] " + stats;

    const std::lock_guard<std::mutex> lock(stderr_mutex());
    if (progress_line() == progress_line_t::counter) std::cerr << '\n';
    std::cerr << '\r' << line << "\033[K";
    if (final) {
      std::cerr << '\n';
      progress_line() = progress_line_t::none;
    } else {
      progress_line() = progress_line_t::bar;
    }
    std::cerr << std::flush;
  }

  const std::string label;
  const std::string unit;
  const uint64_t total;
  const bool interactive;
  const clock::time_point start;
  std::atomic<uint64_t> done{0};
  int last_tenth = 0;
  std::mutex mtx;
  std::condition_variable cv;
  bool stop = false;
  std::thread drawer;
};

#endif
