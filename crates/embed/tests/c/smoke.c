/* A C program against include/bammetrics.h: prints the library's answers,
 * one line each, for crates/embed/tests/c_programs.rs to check.
 *
 *   smoke PREFIX [BIG.SAM]
 *
 * Without BIG.SAM the job that is cancelled is left out (the release script
 * links this program against each library it builds).
 *
 * Run from the repository root: the chain reads tests/data/insert_size.bam. */
#include "bammetrics.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* The number after "key": in a reply, or -1. The reply is one line of
 * compact JSON whose first members are schema, abi, ok and exit_code, so
 * the first hit is the top-level one. */
static long member(const char *reply, const char *key) {
  const char *at = strstr(reply, key);
  return at ? strtol(at + strlen(key), NULL, 10) : -1;
}

int main(int argc, char **argv) {
  if (argc != 2 && argc != 3) {
    fprintf(stderr, "usage: smoke PREFIX [BIG.SAM]\n");
    return 2;
  }
  char json[4096];

  printf("abi=%u\n", (unsigned)BM_ABI_VERSION);

  char *version = bm_version();
  printf("version=%s\n", version);
  bm_free(version);

  snprintf(json, sizeof json, "{\"output\": \"%s\"}", argv[1]);
  char *chain = bm_chain("tests/data/insert_size.bam", "[\"insert_size\"]", json);
  printf("chain=%ld ok=%d\n", member(chain, "\"exit_code\":"),
         strstr(chain, "\"ok\":true") != NULL);
  bm_free(chain);

  char *usage = bm_run_tool(NULL, "{}");
  printf("usage=%ld\n", member(usage, "\"exit_code\":"));
  bm_free(usage);

  if (argc == 3) {
    /* A job cancelled at once: exit code 130. */
    snprintf(json, sizeof json,
             "{\"call\": \"chain\", \"args\": [\"%s\", [\"mark_duplicates\", "
             "\"insert_size\"], {\"output\": \"%s.cancelled\"}]}",
             argv[2], argv[1]);
    bm_job *job = bm_start(json);
    bm_cancel(job);
    char *cancelled = bm_wait(job);
    printf("cancel=%ld\n", member(cancelled, "\"exit_code\":"));
    bm_free(cancelled);
    bm_job_free(job);
  }

  bm_free(NULL);
  return 0;
}
