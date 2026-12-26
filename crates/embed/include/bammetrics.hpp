// BAMmetrics C++ header (C++17, header only) over bammetrics.h.
//
// A call returns a Result that owns the reply text (schema bammetrics.embed/1)
// and frees it with bm_free. The library holds no JSON parser here: a caller
// reads the text with its own. The free functions throw bammetrics::Error when
// the reply says ok is false (kinds usage, input, internal, cancelled); a
// reply that is an answer, such as exit code 10 of qc, does not throw.
//
// Job runs a call on its own thread. Its destructor cancels the call and waits
// for it, so a Job that goes out of scope leaves nothing running.
//
// A call takes its arguments as JSON text, and a path in it is a JSON string:
// quote() makes one.
#ifndef BAMMETRICS_HPP
#define BAMMETRICS_HPP

#include "bammetrics.h"

#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace bammetrics {

// The error of a reply: the `error.kind`, the exit code and the reply itself.
class Error : public std::runtime_error {
 public:
  Error(std::string kind, int exit_code, const std::string& message,
        std::string reply)
      : std::runtime_error(message),
        kind_(std::move(kind)),
        exit_code_(exit_code),
        reply_(std::move(reply)) {}

  // usage, input, internal or cancelled.
  const std::string& kind() const noexcept { return kind_; }
  int exit_code() const noexcept { return exit_code_; }
  // The whole reply, JSON text.
  const std::string& reply() const noexcept { return reply_; }

 private:
  std::string kind_;
  int exit_code_;
  std::string reply_;
};

namespace detail {

// The number after `"key":` in a reply, which is one line of compact JSON
// whose first members are schema, abi, ok, exit_code and error.
inline long number_after(std::string_view reply, std::string_view key) {
  const auto at = reply.find(key);
  if (at == std::string_view::npos) return -1;
  return std::strtol(std::string(reply.substr(at + key.size())).c_str(),
                     nullptr, 10);
}

// The four hexadecimal digits at `pos` as a number.
inline unsigned long hex4(std::string_view reply, std::size_t pos) {
  return std::strtoul(std::string(reply.substr(pos, 4)).c_str(), nullptr, 16);
}

// The string that starts at `pos` (after its opening quote), unescaped. A
// `\u` surrogate pair becomes one four-byte UTF-8 character.
inline std::string string_at(std::string_view reply, std::size_t pos) {
  std::string text;
  for (; pos < reply.size() && reply[pos] != '"'; ++pos) {
    if (reply[pos] != '\\' || pos + 1 >= reply.size()) {
      text += reply[pos];
      continue;
    }
    switch (const char c = reply[++pos]) {
      case 'n': text += '\n'; break;
      case 't': text += '\t'; break;
      case 'r': text += '\r'; break;
      case 'b': text += '\b'; break;
      case 'f': text += '\f'; break;
      case 'u': {
        unsigned long code = hex4(reply, pos + 1);
        pos += 4;
        // A high surrogate and the low one after it are one character.
        if (code >= 0xD800 && code < 0xDC00 && pos + 6 < reply.size() &&
            reply[pos + 1] == '\\' && reply[pos + 2] == 'u') {
          const unsigned long low = hex4(reply, pos + 3);
          if (low >= 0xDC00 && low < 0xE000) {
            code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
            pos += 6;
          }
        }
        if (code < 0x80) {
          text += static_cast<char>(code);
        } else if (code < 0x800) {
          text += static_cast<char>(0xC0 | (code >> 6));
          text += static_cast<char>(0x80 | (code & 0x3F));
        } else if (code < 0x10000) {
          text += static_cast<char>(0xE0 | (code >> 12));
          text += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
          text += static_cast<char>(0x80 | (code & 0x3F));
        } else {
          text += static_cast<char>(0xF0 | (code >> 18));
          text += static_cast<char>(0x80 | ((code >> 12) & 0x3F));
          text += static_cast<char>(0x80 | ((code >> 6) & 0x3F));
          text += static_cast<char>(0x80 | (code & 0x3F));
        }
        break;
      }
      default: text += c;  // " \ /
    }
  }
  return text;
}

// The text of member `key` of the `error` object, or empty.
inline std::string error_member(std::string_view reply, std::string_view key) {
  const auto error = reply.find("\"error\":{");
  if (error == std::string_view::npos) return {};
  const auto at = reply.find(key, error);
  return at == std::string_view::npos ? std::string()
                                      : string_at(reply, at + key.size());
}

}  // namespace detail

// True when `reply` says ok: every reply starts with the same members in the
// same order, so the top-level `ok` is read at its fixed place and a nested
// `"ok":true` (in `rows`) never counts.
inline bool reply_ok(std::string_view reply) noexcept {
  constexpr std::string_view prefix =
      "{\"schema\":\"bammetrics.embed/1\",\"abi\":1,\"ok\":true";
  return reply.substr(0, prefix.size()) == prefix;
}

// One reply of the library, owned. Move only.
class Result {
 public:
  // Takes ownership of `reply`, which bm_free frees. A null pointer (the
  // library never returns one) reads as an internal error.
  explicit Result(char* reply) noexcept : text_(reply, &bm_free) {}

  // The reply, JSON text, valid while this Result lives.
  const char* c_str() const noexcept {
    return text_ ? text_.get()
                 : "{\"ok\":false,\"exit_code\":1,\"error\":{\"kind\":"
                   "\"internal\",\"message\":\"no reply\"}}";
  }
  std::string_view view() const noexcept { return c_str(); }
  std::string str() const { return std::string(view()); }

  // False exactly when `error` is set.
  bool ok() const noexcept { return reply_ok(view()); }
  // The call's exit code: the command's own, 130 for a cancel.
  int exit_code() const noexcept {
    return static_cast<int>(detail::number_after(view(), "\"exit_code\":"));
  }
  // `error.kind`, or empty when ok.
  std::string error_kind() const {
    return detail::error_member(view(), "\"kind\":\"");
  }
  std::string error_message() const {
    return detail::error_member(view(), "\"message\":\"");
  }

  // Throws Error when the reply is an error; returns this otherwise.
  Result&& checked() && {
    if (!ok()) {
      throw Error(error_kind(), exit_code(), error_message(), str());
    }
    return std::move(*this);
  }

 private:
  std::unique_ptr<char, decltype(&bm_free)> text_;
};

// `s` as a JSON string with its quotes.
inline std::string quote(std::string_view s) {
  std::string out = "\"";
  for (const char c : s) {
    switch (c) {
      case '"': out += "\\\""; break;
      case '\\': out += "\\\\"; break;
      case '\n': out += "\\n"; break;
      case '\r': out += "\\r"; break;
      case '\t': out += "\\t"; break;
      default:
        if (static_cast<unsigned char>(c) < 0x20) {
          char buf[8];
          std::snprintf(buf, sizeof buf, "\\u%04x", static_cast<unsigned>(c));
          out += buf;
        } else {
          out += c;
        }
    }
  }
  return out + '"';
}

// The `--version --json` object, in `rows`.
inline Result version() { return Result(bm_version()).checked(); }

// The tools-1 listing, in `rows`.
inline Result tools() { return Result(bm_tools()).checked(); }

// A Picard tool by its name; `options_json` an object of keys to values.
inline Result run_tool(const std::string& name,
                       const std::string& options_json = "{}") {
  return Result(bm_run_tool(name.c_str(), options_json.c_str())).checked();
}

// `bammetrics chain SOURCE + STEP ...`; `steps_json` an array of verbs or
// `{"verb": ..., "options": {...}}`, `options_json` an object. A null
// `source` leaves the source to a plan file.
inline Result chain(const char* source, const std::string& steps_json,
                    const std::string& options_json = "{}") {
  return Result(bm_chain(source, steps_json.c_str(), options_json.c_str()))
      .checked();
}

// `bammetrics qc ARGV`, `check ARGV`, `report ARGV`: `argv_json` an array of
// strings, or `{"args": [...], "config": true}` to read the config file.
inline Result qc(const std::string& argv_json) {
  return Result(bm_qc(argv_json.c_str())).checked();
}
inline Result check(const std::string& argv_json) {
  return Result(bm_check(argv_json.c_str())).checked();
}
inline Result report(const std::string& argv_json) {
  return Result(bm_report(argv_json.c_str())).checked();
}

// The metrics-1 document of a metrics file, in `rows`.
inline Result read_table(const std::string& path) {
  return Result(bm_read_table(path.c_str())).checked();
}

// A call running on its own thread. The destructor cancels it and waits.
//
// Threads: cancel() and wait() may run on any thread while another thread
// waits. The destructor and a move-assignment over a running job cancel the
// call, then wait for every thread inside wait() to return before
// bm_job_free, so a waiter never reads a freed job. A thread waiting on a
// job that is moved from keeps waiting on the same call.
class Job {
 public:
  // `call_json` is `{"call": "chain", "args": [...]}`; see bm_start.
  explicit Job(const std::string& call_json)
      : state_(std::make_shared<State>(bm_start(call_json.c_str()))) {}

  // `{"call": "chain", "args": [source, steps, options]}`.
  static Job chain(const std::string& source, const std::string& steps_json,
                   const std::string& options_json = "{}") {
    return Job("{\"call\": \"chain\", \"args\": [" + quote(source) + ", " +
               steps_json + ", " + options_json + "]}");
  }

  Job(Job&& other) noexcept = default;
  Job& operator=(Job&& other) noexcept {
    if (this != &other) {
      finish();
      state_ = std::move(other.state_);
    }
    return *this;
  }
  Job(const Job&) = delete;
  Job& operator=(const Job&) = delete;
  ~Job() { finish(); }

  // Ask the call to stop; it replies with exit code 130 and kind cancelled.
  void cancel() noexcept {
    if (!state_) return;
    std::lock_guard<std::mutex> lock(state_->mutex);
    if (state_->job != nullptr) bm_cancel(state_->job);
  }

  // Wait for the call. The reply is returned whatever it says. The job stays
  // valid: cancel() from another thread during the wait is allowed, and a
  // second wait returns the same reply.
  Result wait_reply() {
    // A copy of the state keeps it alive if this Job is moved from meanwhile.
    std::shared_ptr<State> state = state_;
    if (!state) return Result(bm_wait(nullptr));
    bm_job* job;
    {
      std::lock_guard<std::mutex> lock(state->mutex);
      job = state->job;
      if (job != nullptr) ++state->waiters;
    }
    Result reply(bm_wait(job));
    if (job != nullptr) {
      std::lock_guard<std::mutex> lock(state->mutex);
      if (--state->waiters == 0) state->idle.notify_all();
    }
    return reply;
  }

  // Wait for the call; throws Error for an error reply, a cancel included.
  Result wait() { return wait_reply().checked(); }

 private:
  // The job and the threads inside wait_reply(), shared with each waiter.
  struct State {
    explicit State(bm_job* started) : job(started) {}
    std::mutex mutex;
    std::condition_variable idle;
    bm_job* job;
    int waiters = 0;
  };

  // Cancel a call still running, wait for the waiters, then free the job
  // (bm_job_free joins the call's thread).
  void finish() noexcept {
    if (!state_) return;
    bm_job* job;
    {
      std::unique_lock<std::mutex> lock(state_->mutex);
      job = std::exchange(state_->job, nullptr);
      if (job == nullptr) return;
      bm_cancel(job);
      state_->idle.wait(lock, [this] { return state_->waiters == 0; });
    }
    bm_job_free(job);
  }

  std::shared_ptr<State> state_;
};

}  // namespace bammetrics

#endif  // BAMMETRICS_HPP
