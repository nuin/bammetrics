// A C++17 program against include/bammetrics.hpp: prints the library's
// answers, one line each, for crates/embed/tests/c_programs.rs to check.
//
//   smoke PREFIX BIG.SAM
//
// Run from the repository root: the chain reads tests/data/insert_size.bam.
#include "bammetrics.hpp"

#include <chrono>
#include <iostream>
#include <memory>
#include <string>
#include <thread>

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: smoke PREFIX BIG.SAM\n";
    return 2;
  }
  const std::string prefix = argv[1];

  std::cout << "abi=" << BM_ABI_VERSION << "\n";
  std::cout << "version=" << bammetrics::version().c_str() << "\n";

  const auto chain = bammetrics::chain(
      "tests/data/insert_size.bam", "[\"insert_size\"]",
      "{\"output\": " + bammetrics::quote(prefix) + "}");
  std::cout << "chain=" << chain.exit_code() << " ok=" << chain.ok() << "\n";

  try {
    bammetrics::run_tool("NoSuchTool");
    std::cout << "usage=none\n";
  } catch (const bammetrics::Error& e) {
    std::cout << "usage=" << e.kind() << " exit=" << e.exit_code()
              << " message=" << e.what() << "\n";
  }

  // A job cancelled at once: kind cancelled, exit code 130.
  auto job = bammetrics::Job::chain(
      argv[2], "[\"mark_duplicates\", \"insert_size\"]",
      "{\"output\": " + bammetrics::quote(prefix + ".cancelled") + "}");
  job.cancel();
  try {
    job.wait();
    std::cout << "cancel=none\n";
  } catch (const bammetrics::Error& e) {
    std::cout << "cancel=" << e.exit_code() << " kind=" << e.kind() << "\n";
  }

  // A job that goes out of scope is cancelled and joined.
  {
    bammetrics::Job dropped = bammetrics::Job::chain(
        argv[2], "[\"mark_duplicates\", \"insert_size\"]",
        "{\"output\": " + bammetrics::quote(prefix + ".dropped") + "}");
  }
  std::cout << "dropped=ok\n";

  // The destructor while another thread waits: it cancels, waits for the
  // waiter to return, then frees the job; the waiter gets 130.
  {
    auto held = std::make_unique<bammetrics::Job>(bammetrics::Job::chain(
        argv[2], "[\"mark_duplicates\", \"insert_size\"]",
        "{\"output\": " + bammetrics::quote(prefix + ".waited") + "}"));
    bammetrics::Job* raw = held.get();
    long long waited = -1;
    std::thread waiter([raw, &waited] { waited = raw->wait_reply().exit_code(); });
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    held.reset();
    waiter.join();
    std::cout << "waited=" << waited << "\n";
  }

  // A failed reply whose rows hold `"ok":true` is not ok.
  const char* nested =
      "{\"schema\":\"bammetrics.embed/1\",\"abi\":1,\"ok\":false,"
      "\"exit_code\":1,\"error\":{\"kind\":\"input\",\"message\":\"x\"},"
      "\"files\":[],\"rows\":{\"ok\":true},\"stdout\":null,\"log\":[]}";
  std::cout << "nested_ok=" << bammetrics::reply_ok(nested) << "\n";

  // A surrogate pair is one character of four UTF-8 bytes.
  const std::string pair =
      bammetrics::detail::string_at("\\ud83d\\ude00\"", 0);
  std::cout << "pair=" << pair.size() << " "
            << (pair == "\xF0\x9F\x98\x80" ? "U+1F600" : "wrong") << "\n";
  return 0;
}
