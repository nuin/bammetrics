// A C++17 program against include/bammetrics.hpp: prints the library's
// answers, one line each, for crates/embed/tests/c_programs.rs to check.
//
//   smoke PREFIX BIG.SAM
//
// Run from the repository root: the chain reads tests/data/insert_size.bam.
#include "bammetrics.hpp"

#include <iostream>
#include <string>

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
  return 0;
}
