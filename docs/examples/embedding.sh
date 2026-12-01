#!/usr/bin/env bash
# Shell examples of docs/embedding.md. Run from the repository root:
#   bash docs/examples/embedding.sh
# Each block between the "# ---" lines is copied verbatim into the doc; a test
# keeps the two equal. Expected output follows each block as comments.
set -euo pipefail

BAMMETRICS=${BAMMETRICS:-target/release/bammetrics}
BAM=${BAM:-tests/data/insert_size.bam}
OUT=$(mktemp -d)
trap 'rm -rf "$OUT"' EXIT

# --- version gate
"$BAMMETRICS" --version --json | jq -e '.version | split(".") | map(tonumber) >= [0,34,5]'
# true
# ---

# --- tool list and count
"$BAMMETRICS" tools --format json | jq -r '.tools[:3][].verb'
"$BAMMETRICS" tools --format json | jq '.tools | length'
"$BAMMETRICS" tools --format json | jq '[.tools[] | select(.chain_role == "tap")] | length'
# insert-size
# alignment-summary
# quality-yield
# 77
# 22
# ---

# --- one verb
"$BAMMETRICS" help insert-size --format json | jq -c '{verb,class,chain_role}'
# {"verb":"insert-size","class":"CollectInsertSizeMetrics","chain_role":"tap"}
# ---

# --- chain status, run twice
for run in 1 2; do
  "$BAMMETRICS" chain "$BAM" -o "$OUT/c" --resume + insert-size + quality-yield > /dev/null 2>&1
  jq -r '.steps[] | "\(.id)\t\(.status)\t\(.skipped)"' "$OUT/c.manifest.json"
done
# run 1: insert-size@in  ok  false      quality-yield@in  ok  false
# run 2: insert-size@in  ok  true       quality-yield@in  ok  true
# ---

# --- verdict
"$BAMMETRICS" qc "$BAM" -o "$OUT/q" --preset generic > /dev/null 2>&1
jq -r .status "$OUT/q.verdict.json"
# pass
# ---

# --- metrics as JSON
"$BAMMETRICS" insert-size "$BAM" -o "$OUT/m.txt" --format picard,json > /dev/null 2>&1
jq -c '{schema, columns: .columns[0:3]}' "$OUT/m.txt.json"
# {"schema":"bammetrics.metrics/1","columns":["MEDIAN_INSERT_SIZE","MODE_INSERT_SIZE","MEDIAN_ABSOLUTE_DEVIATION"]}
# ---

# --- events
"$BAMMETRICS" qc "$BAM" -o "$OUT/e" --preset generic --format jsonl 2> /dev/null | jq -r .event | sort | uniq -c
# 6 check, 1 done, 6 file, 1 start
# ---
