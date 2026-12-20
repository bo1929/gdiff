#ifndef _MSG_HPP
#define _MSG_HPP

#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <utility>

#define assertm(exp, msg) assert(((void)(msg), exp))

// --verbose: report progress even when stderr is not a TTY, and per-reference detail.
extern bool verbose;

inline bool stderr_is_tty() noexcept { return isatty(STDERR_FILENO) != 0; }

// Serializes stderr between messages and progress bars redrawn from another thread.
inline std::mutex& stderr_mutex() noexcept
{
  static std::mutex mtx;
  return mtx;
}

// What occupies the current stderr line: a progress_continue() counter or a ProgressBar.
enum class progress_line_t : uint8_t
{
  none,
  counter,
  bar
};

inline progress_line_t& progress_line() noexcept
{
  static progress_line_t state = progress_line_t::none;
  return state;
}

// Requires stderr_mutex(). A counter line is kept; a bar is erased and redraws below the message.
inline void close_progress_line_locked()
{
  if (progress_line() == progress_line_t::counter) std::cerr << '\n';
  if (progress_line() == progress_line_t::bar) std::cerr << "\r\033[K";
  progress_line() = progress_line_t::none;
}

inline void close_progress_line()
{
  const std::lock_guard<std::mutex> lock(stderr_mutex());
  close_progress_line_locked();
}

// Progress line "<label> <done>/<total>..."; silent unless stderr is a TTY or --verbose.
inline void progress_continue(const std::string& label, uint64_t done, uint64_t total)
{
  const bool interactive = stderr_is_tty();
  if (!interactive && !verbose) return;
  const std::lock_guard<std::mutex> lock(stderr_mutex());
  if (interactive) std::cerr << '\r';
  std::cerr << label << ' ' << done << '/' << total << (interactive ? "..." : "...\n") << std::flush;
  if (interactive) progress_line() = progress_line_t::counter;
}

// Finish a progress line; pairs with progress_continue().
inline void progress_done() { close_progress_line(); }

inline std::string concat_msg() { return {}; }

template<typename... Args>
inline std::string concat_msg(Args&&... args)
{
  std::ostringstream oss;
  oss << std::boolalpha;
  (oss << ... << std::forward<Args>(args));
  return oss.str();
}

template<typename... Args>
inline void error_msg(Args&&... args)
{
  const std::string msg = concat_msg(std::forward<Args>(args)...);
  const std::lock_guard<std::mutex> lock(stderr_mutex());
  close_progress_line_locked();
  std::cerr << "[ERROR] " << msg << std::endl;
}

// Unrecoverable error; `main` reports it and exits. Safe to throw on worker threads.
struct fatal_error : std::runtime_error
{
  using std::runtime_error::runtime_error;
};

// For callers that have already reported the error with error_msg().
[[noreturn]] inline void exit_failure(int code = EXIT_FAILURE)
{
  close_progress_line();
  std::exit(code);
}

[[noreturn]] inline void error_exit(const std::string& msg) { throw fatal_error(msg); }

template<typename... Args>
inline void warn_msg(Args&&... args)
{
  const std::string msg = concat_msg(std::forward<Args>(args)...);
  const std::lock_guard<std::mutex> lock(stderr_mutex());
  close_progress_line_locked();
  std::cerr << "[WARNING] " << msg << std::endl;
}

template<typename... Args>
inline void info_msg(Args&&... args)
{
  const std::string msg = concat_msg(std::forward<Args>(args)...);
  const std::lock_guard<std::mutex> lock(stderr_mutex());
  close_progress_line_locked();
  std::cerr << msg << '\n';
}

template<typename... Args>
inline void verbose_msg(Args&&... args)
{
  if (verbose) info_msg(std::forward<Args>(args)...);
}

template<typename stream_t>
inline void check_fstream(const stream_t& stream, const std::string& msg, const std::string& path)
{
  if (!stream.good()) {
    if (!path.empty()) {
      error_exit(msg + ": " + path);
    } else {
      error_exit(msg);
    }
  }
}

#endif
