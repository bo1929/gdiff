#!/bin/bash
set -euo pipefail

# End-to-end regression for gdiff.
#
# The phases are self-validating: they assert invariants (option equivalence, thread invariance,
# round trips, refused inputs) rather than comparing against golden files, so they widen coverage
# without adding ground truth to maintain.
#
# Everything is written under one scratch directory that is removed on exit, so a run never
# leaves files in the repository and an interrupted run cleans up after itself.

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"

GDIFF="../gdiff"
NPROC="${NPROC:-4}"
# Pin the sketch parameters so a default change cannot silently alter the results the phases
# assert on: -k/-w/-h plus --frac and -l (the sampled-window length).
SKETCHING_OPTS="-k 27 -w 31 -h 11 --frac 1.0 -l 500"

if [ ! -x "$GDIFF" ]; then
  echo "ERROR: gdiff binary not found at $GDIFF"
  echo "Run 'make' first."
  exit 1
fi

WORK="$(mktemp -d "${TMPDIR:-/tmp}/gdiff-regression.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT

FAIL=0
fail() {
  echo "FAIL: $*"
  FAIL=1
}

wait_slot() {
  while [ "$(jobs -rp | wc -l)" -ge "$NPROC" ]; do wait -n 2>/dev/null || true; done
}

# Every output is headed by two `#` provenance lines: the invocation, then the version with a
# timestamp. Both differ between runs by construction, so comparisons must drop them.
strip_comments() { grep -v '^#' "$1" || true; }

# True when an output holds at least one data line, i.e. more than its provenance header.
has_data() { [ -n "$(strip_comments "$1")" ]; }

# True when a TSV holds at least one record, i.e. more than its column header.
has_records() { [ -n "$(strip_comments "$1" | awk 'NR == 2 { print; exit }')" ]; }

first_query="$(cut -f1 genome_pairs.txt | head -n 1)"
first_ref="$(cut -f2 genome_pairs.txt | head -n 1)"
# Two distinct genomes, for the phases that need a pair of sketches.
names=($(head -n 2 genome_names.txt))

# -- Phase 0: sketch every genome into the scratch directory -------------------
echo "=== Phase 0: Sketching ==="
mkdir -p "$WORK/sketches"
while read -r name; do
  "$GDIFF" sketch $SKETCHING_OPTS -i "genomes/${name}.fna.gz" -o "$WORK/sketches/${name}.gs" 2>/dev/null &
  wait_slot
done < genome_names.txt
wait

# -- Phase 1: refused inputs ---------------------------------------------------
echo "=== Phase 1: refused inputs ==="
refused_query="genomes/${first_query}.fna.gz"
refused_ref="$WORK/sketches/${first_ref}.gs"
# detect budgets automatic thresholds: --probes is bounded to [2, 16].
if "$GDIFF" detect --probes 1 -l 500 "$refused_query" "$refused_ref" >/dev/null 2>&1; then
  fail "detect accepted --probes 1"
fi
if "$GDIFF" detect --probes 17 -l 500 "$refused_query" "$refused_ref" >/dev/null 2>&1; then
  fail "detect accepted --probes 17"
fi
# detect has no --independent-levels any more; it enumerates every threshold.
if "$GDIFF" detect --independent-levels -l 500 "$refused_query" "$refused_ref" >/dev/null 2>&1; then
  fail "detect still accepts --independent-levels"
fi
echo "PASS: refused inputs"

# -- Phase 2: dist -------------------------------------------------------------
echo "=== Phase 2: dist ==="
sketch_a="$WORK/sketches/${names[0]}.gs"
sketch_b="$WORK/sketches/${names[1]}.gs"

# A self-pair exercises the symmetric reconciliation on real data.
"$GDIFF" dist "$sketch_a" "$sketch_a" > "$WORK/dist_self.tsv" 2>/dev/null
has_data "$WORK/dist_self.tsv" || fail "dist produced no output"

# Two lists select the same cross product as two positionals.
"$GDIFF" dist "$sketch_a" "$sketch_b" > "$WORK/dist_pos.tsv" 2>/dev/null
printf '%s\n' "$sketch_a" > "$WORK/list_a.txt"
printf '%s\n' "$sketch_b" > "$WORK/list_b.txt"
"$GDIFF" dist --list-a "$WORK/list_a.txt" --list-b "$WORK/list_b.txt" > "$WORK/dist_list.tsv" 2>/dev/null
strip_comments "$WORK/dist_pos.tsv" > "$WORK/dist_pos.data"
strip_comments "$WORK/dist_list.tsv" > "$WORK/dist_list.data"
cmp -s "$WORK/dist_pos.data" "$WORK/dist_list.data" ||
  fail "dist --list-a/--list-b differ from the positional form"

"$GDIFF" dist --list-a "$WORK/list_a.txt" "$sketch_b" > "$WORK/dist_mixed.tsv" 2>/dev/null
cmp -s "$WORK/dist_pos.data" <(strip_comments "$WORK/dist_mixed.tsv") || fail "dist list A with positional B differs"
"$GDIFF" dist "$sketch_a" --list-b "$WORK/list_b.txt" > "$WORK/dist_mixed.tsv" 2>/dev/null
cmp -s "$WORK/dist_pos.data" <(strip_comments "$WORK/dist_mixed.tsv") || fail "dist positional A with list B differs"
: > "$WORK/empty_b.txt"
if "$GDIFF" dist "$sketch_a" --list-b "$WORK/empty_b.txt" -o "$WORK/empty_b.tsv" >/dev/null 2>&1; then
  fail "dist accepted an empty set B"
fi
[ ! -e "$WORK/empty_b.tsv" ] || fail "dist opened output before rejecting set B"

# The summary header names the per-direction statistics.
[ "$(strip_comments "$WORK/dist_pos.tsv" | head -n 1 | cut -f3-10)" = \
  "$(printf 'd\tn\td_median_ab\td_median_ba\td_mean_ab\td_mean_ba\td_max_ab\td_max_ba')" ] ||
  fail "dist summary header changed"

# -o must write exactly what stdout would.
"$GDIFF" dist -o "$WORK/dist_o.tsv" "$sketch_a" "$sketch_b" >/dev/null 2>&1
strip_comments "$WORK/dist_o.tsv" > "$WORK/dist_o.data"
cmp -s "$WORK/dist_pos.data" "$WORK/dist_o.data" || fail "dist -o differs from the stdout report"

# --output-samples switches to one line per sampled window.
"$GDIFF" dist --output-samples "$sketch_a" "$sketch_b" > "$WORK/dist_samples.tsv" 2>/dev/null
has_data "$WORK/dist_samples.tsv" || fail "dist --output-samples produced no output"
[ "$(strip_comments "$WORK/dist_samples.tsv" | head -n 1 | cut -f1)" = "seq" ] ||
  fail "dist --output-samples header changed"
[ "$(strip_comments "$WORK/dist_samples.tsv" | head -n 1 | cut -f6)" = "direction" ] ||
  fail "dist --output-samples lost the direction column"
# The sketch is canonical, so the samples carry no strand column.
strip_comments "$WORK/dist_samples.tsv" | head -n 1 | grep -q "strand" &&
  fail "dist --output-samples kept a strand column for a canonical sketch"
echo "PASS: dist"

# -- Phase 3: roll -------------------------------------------------------------
echo "=== Phase 3: roll ==="
"$GDIFF" roll -l 100 -s 500 "genomes/${first_query}.fna.gz" "$sketch_a" > "$WORK/roll.tsv" 2>/dev/null
has_data "$WORK/roll.tsv" || fail "roll produced no output"
[ "$(strip_comments "$WORK/roll.tsv" | head -n 1 | cut -f1)" = "seq" ] || fail "roll header changed"
# The sketch is canonical, so the profile carries no strand column either.
[ "$(strip_comments "$WORK/roll.tsv" | head -n 1 | awk -F'\t' '{ print NF }')" -eq 6 ] ||
  fail "roll kept a strand column for a canonical sketch"

"$GDIFF" roll -l 100 -s 500 -o "$WORK/roll_o.tsv" \
  "genomes/${first_query}.fna.gz" "$sketch_a" >/dev/null 2>&1
strip_comments "$WORK/roll.tsv" > "$WORK/roll.data"
strip_comments "$WORK/roll_o.tsv" > "$WORK/roll_o.data"
cmp -s "$WORK/roll.data" "$WORK/roll_o.data" || fail "roll -o differs from the stdout report"
echo "PASS: roll"

# -- Phase 4: merge and info ---------------------------------------------------
echo "=== Phase 4: merge and info ==="
"$GDIFF" merge "$sketch_a" "$sketch_b" -o "$WORK/merged.gs" >/dev/null 2>&1
"$GDIFF" info "$WORK/merged.gs" > "$WORK/info.txt" 2>/dev/null

grep -qE '^Sketches:[[:space:]]+2$' "$WORK/info.txt" || fail "merged container does not hold two sketches"
blocks="$(grep -c '^\[Sketch ' "$WORK/info.txt" || true)"
[ "$blocks" = "2" ] || fail "info reported $blocks sketch blocks, expected 2"

# A merged container is an ordinary input, and its within-set comparison is the same
# whether it is given positionally or through --list-a.
"$GDIFF" dist "$WORK/merged.gs" > "$WORK/dist_merged.tsv" 2>/dev/null
has_data "$WORK/dist_merged.tsv" || fail "dist rejected the merged container"
printf '%s\n' "$WORK/merged.gs" > "$WORK/list_merged.txt"
"$GDIFF" dist --list-a "$WORK/list_merged.txt" > "$WORK/dist_merged_list.tsv" 2>/dev/null
strip_comments "$WORK/dist_merged.tsv" > "$WORK/dist_merged.data"
strip_comments "$WORK/dist_merged_list.tsv" > "$WORK/dist_merged_list.data"
cmp -s "$WORK/dist_merged.data" "$WORK/dist_merged_list.data" ||
  fail "dist --list-a differs from the positional form for a within-set pair"

# Containers with different configurations cannot be merged, and a refusal writes nothing.
"$GDIFF" sketch -k 23 -i "genomes/${names[0]}.fna.gz" -o "$WORK/k23.gs" >/dev/null 2>&1
if "$GDIFF" merge -i "$WORK/merged.gs" -i "$WORK/k23.gs" -o "$WORK/refused.gs" >/dev/null 2>&1; then
  fail "merge accepted containers with different configurations"
fi
[ -e "$WORK/refused.gs" ] && fail "a refused merge left an output file behind"
echo "PASS: merge and info"

# -- Phase 5: provenance header ------------------------------------------------
echo "=== Phase 5: provenance header ==="
# Text outputs carry the two lines in the data stream; sketch and merge write a binary container,
# so theirs go to stderr.
for probe in detect dist roll info; do
  case "$probe" in
    detect) "$GDIFF" detect -l 500 --thresholds 0.1 "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
              > "$WORK/prov_$probe.txt" 2>/dev/null ;;
    dist) "$GDIFF" dist "$sketch_a" "$sketch_b" > "$WORK/prov_$probe.txt" 2>/dev/null ;;
    roll) "$GDIFF" roll -l 100 -s 500 "genomes/${first_query}.fna.gz" "$sketch_a" \
            > "$WORK/prov_$probe.txt" 2>/dev/null ;;
    info) "$GDIFF" info -i "$sketch_a" > "$WORK/prov_$probe.txt" 2>/dev/null ;;
  esac
  [ "$(head -n 1 "$WORK/prov_$probe.txt" | cut -c1-14)" = "# invocation: " ] ||
    fail "$probe output is missing its invocation line"
  [ "$(head -n 2 "$WORK/prov_$probe.txt" | tail -n 1 | cut -c1-11)" = "# version: " ] ||
    fail "$probe output is missing its version line"
done

for probe in sketch merge; do
  if [ "$probe" = "sketch" ]; then
    "$GDIFF" sketch -k 27 -w 31 -h 11 -i "genomes/${first_query}.fna.gz" \
      -o "$WORK/prov_sketch.gs" >/dev/null 2> "$WORK/prov_$probe.txt"
  else
    "$GDIFF" merge -i "$sketch_a" -i "$sketch_b" -o "$WORK/prov_merge.gs" >/dev/null 2> "$WORK/prov_$probe.txt"
  fi
  grep -q '^# invocation: ' "$WORK/prov_$probe.txt" || fail "$probe stderr is missing its invocation line"
  grep -q '^# version: gdiff ' "$WORK/prov_$probe.txt" || fail "$probe stderr is missing its version line"
done
echo "PASS: provenance header"

# -- Phase 6: ambiguous runs split extraction ---------------------------------
# The corpus genomes carry no long ambiguous run, so this builds one: two mutated blocks with a
# 50-base N run between them, detected against the genome's own sketch. Skip handling has to split
# the sequence at the run, so no record may carry data on both sides of it.
echo "=== Phase 6: N-run splitting ==="
gzip -dc "genomes/${first_query}.fna.gz" | awk '
  BEGIN { srand(1) }
  /^>/ { if (n++) exit; print; next }
  {
    out = ""
    for (i = 1; i <= length($0); i++) {
      pos++
      c = substr($0, i, 1)
      if (pos >= 20001 && pos <= 20050) c = "N"
      else if ((pos >= 10001 && pos <= 20000) || (pos >= 20051 && pos <= 30050)) c = substr("ACGT", int(rand() * 4) + 1, 1)
      out = out c
    }
    printf "%s\n", out
  }' > "$WORK/nrun.fa"

nrun_detect() {
  "$GDIFF" detect -l 5000 --thresholds 0.45 --hdist-th 4 --tail-prob 1 \
    "$WORK/nrun.fa" "$WORK/sketches/${first_query}.gs" > "$1" 2>/dev/null
}
nrun_detect "$WORK/nrun.tsv" || fail "detect failed on an N-run query"
strip_comments "$WORK/nrun.tsv" > "$WORK/nrun.data"
nrows="$(awk 'NR>1' "$WORK/nrun.data" | wc -l | tr -d ' ')"
[ "$nrows" -gt 0 ] || fail "detect produced no records for an N-run query"

# A record may reach a few bases into the run - the k-mers overlapping its start are simply not
# scored - but none may carry data on both sides of it, and none may leave the sequence.
if ! awk -F'\t' 'NR>1 { if ($2 <= 19901 && $3 >= 20150) bad=1; if ($2 < 1 || $3 > $4) bad=2 } END { exit bad ? 1 : 0 }' \
  "$WORK/nrun.data"; then
  fail "a detect record crossed the N run or left the sequence"
fi
# Both mutated blocks must be reported separately, one on each side of the run.
awk -F'\t' 'NR>1 { if ($2 < 20001) left++; if ($2 > 20050) right++ } END { exit (left > 0 && right > 0) ? 0 : 1 }' \
  "$WORK/nrun.data" || fail "the N run did not separate the two mutated blocks"
# Same input, same output.
nrun_detect "$WORK/nrun2.tsv" || fail "the second N-run detect failed"
cmp -s "$WORK/nrun.data" <(strip_comments "$WORK/nrun2.tsv") || fail "detect output is not stable on an N-run query"
echo "PASS: N-run splitting"

# -- Phase 7: CLI inputs and output paths --------------------------------------
echo "=== Phase 7: CLI inputs and output paths ==="
mkdir -p "$WORK/cli/lists"
printf '>sample\nACGTTACGAGTCAGCATGTCAGATGCATGGCTACGTACGAGTAACGGT\n' > "$WORK/cli/query.fa"
printf 'listed\tquery.fa\n' > "$WORK/cli/lists/inputs.txt"
(cd "$WORK/cli" && "$SCRIPT_DIR/$GDIFF" sketch --input-list lists/inputs.txt query.fa -l 0 \
  --output combined.gs) >/dev/null 2>&1
(cd "$WORK" && "$SCRIPT_DIR/$GDIFF" info "$WORK/cli/combined.gs" -o -) > "$WORK/cli/info.txt"
[ ! -e "$WORK/-" ] || fail "-o - created a file"
grep -qE '^Sketches:[[:space:]]+2$' "$WORK/cli/info.txt" || fail "sketch lost mixed inputs"
grep -qE '^  Name:[[:space:]]+listed$' "$WORK/cli/info.txt" || fail "sketch lost the list entry name"

"$GDIFF" sketch -k 27 -w 31 -h 11 --frac 0.5 -l 500 "$WORK/cli/query.fa" \
  -o "$WORK/cli/different_frac.gs" >/dev/null 2>&1
if "$GDIFF" merge "$sketch_a" "$WORK/cli/different_frac.gs" -o "$WORK/cli/bad_merge.gs" >/dev/null 2>&1; then
  fail "merge accepted different bucket layouts"
fi
[ ! -e "$WORK/cli/bad_merge.gs" ] || fail "merge opened output before checking bucket layouts"

"$GDIFF" --version > "$WORK/version.txt" || fail "--version failed"
[ -s "$WORK/version.txt" ] || fail "--version printed nothing"
version="$(cat "$WORK/version.txt")"
"$GDIFF" > "$WORK/help-bare.txt" 2> "$WORK/help-bare.err" || fail "gdiff without arguments failed"
"$GDIFF" --help > "$WORK/help.txt" || fail "--help failed"
cmp -s "$WORK/help-bare.txt" "$WORK/help.txt" || fail "gdiff without arguments differs from --help"
[ ! -s "$WORK/help-bare.err" ] || fail "gdiff without arguments wrote to stderr"
grep -Fq "$version" "$WORK/help.txt" || fail "--help omitted the version"
for subcommand in sketch detect dist merge info roll trace; do
  "$GDIFF" "$subcommand" --help > "$WORK/help-$subcommand.txt" || fail "$subcommand --help failed"
  grep -Fq "$version" "$WORK/help-$subcommand.txt" || fail "$subcommand --help omitted the version"
  "$GDIFF" "$subcommand" > "$WORK/bare-$subcommand.txt" 2> "$WORK/bare-$subcommand.err" || fail "$subcommand without arguments failed"
  cmp -s "$WORK/bare-$subcommand.txt" "$WORK/help-$subcommand.txt" || fail "$subcommand without arguments differs from --help"
  [ ! -s "$WORK/bare-$subcommand.err" ] || fail "$subcommand without arguments wrote to stderr"
done
if grep -qE '^[[:blank:]]{20,}[^[:blank:]]' "$WORK/help.txt" "$WORK"/help-*.txt; then
  fail "help contains a wrapped description"
fi
echo "PASS: CLI inputs and output paths"

# -- Phase 8: detect -----------------------------------------------------------
echo "=== Phase 8: detect ==="
DETECT_OPTS="-l 500 --hdist-th 4 --sample-size 100 --thresholds 0.02 0.3 --tail-prob 1"
detect_once() { # $1 = output file
  "$GDIFF" detect $DETECT_OPTS "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
    > "$1" 2>/dev/null
}

detect_once "$WORK/detect.tsv" || fail "detect failed"
has_records "$WORK/detect.tsv" || fail "detect produced no records"
grep -q '^# window_model	' "$WORK/detect.tsv" && fail "detect still reports a # window_model line"
[ "$(strip_comments "$WORK/detect.tsv" | head -n 1)" = \
  "$(printf 'seq\tstart\tend\tL\treference\tthreshold\tside\td\td_seq\tp_tail')" ] ||
  fail "detect header changed"

# -o must write exactly what stdout would, and the run must be deterministic.
"$GDIFF" detect $DETECT_OPTS "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
  -o "$WORK/detect_o.tsv" >/dev/null 2>&1 || fail "detect -o failed"
strip_comments "$WORK/detect.tsv" > "$WORK/detect.data"
strip_comments "$WORK/detect_o.tsv" > "$WORK/detect_o.data"
cmp -s "$WORK/detect.data" "$WORK/detect_o.data" || fail "detect -o differs from the stdout report"
detect_once "$WORK/detect_repeat.tsv"
strip_comments "$WORK/detect_repeat.tsv" > "$WORK/detect_repeat.data"
cmp -s "$WORK/detect.data" "$WORK/detect_repeat.data" || fail "detect output is not stable"

# Every record names one of the given cutoffs on the matching side of d_seq, stays inside the
# sequence, and carries a tail probability (or NA).
if ! strip_comments "$WORK/detect.tsv" | awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
  {
    th = $(col["threshold"]) + 0
    ds = $(col["d_seq"]) + 0
    if (th != 0.02 && th != 0.3) bad = 4
    else if (th <= ds && $(col["side"]) != "low") bad = 5
    else if (th > ds && $(col["side"]) != "high") bad = 6
    else if ($(col["start"]) < 1 || $(col["end"]) > $(col["L"])) bad = 7
    else if ($(col["p_tail"]) != "NA" &&
             ($(col["p_tail"]) + 0 < 0 || $(col["p_tail"]) + 0 > 1)) bad = 8
  }
  END { exit bad ? 1 : 0 }'; then
  fail "a detect record carried an unexpected threshold, side, coordinate, or tail"
fi

# The default path places automatic probes on both sides and applies --tail-prob 0.05.
"$GDIFF" detect -l 500 --hdist-th 4 --sample-size 100 --tail-prob 1 \
  "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
  > "$WORK/detect_probes.tsv" 2>/dev/null || fail "detect with default --probes failed"
has_records "$WORK/detect_probes.tsv" || fail "detect with default --probes produced no records"
[ "$(strip_comments "$WORK/detect_probes.tsv" | head -n 1)" = \
  "$(printf 'seq\tstart\tend\tL\treference\tthreshold\tside\td\td_seq\tp_tail')" ] ||
  fail "detect default-probe header changed"
strip_comments "$WORK/detect_probes.tsv" | awk -F'\t' 'NR>1 && $7=="low" { found=1 } END { exit found ? 0 : 1 }' ||
  fail "detect with default --probes reported no low-side rows"
strip_comments "$WORK/detect_probes.tsv" | awk -F'\t' 'NR>1 && $7=="high" { found=1 } END { exit found ? 0 : 1 }' ||
  fail "detect with default --probes reported no high-side rows"

"$GDIFF" detect -l 500 --hdist-th 4 --sample-size 100 \
  "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
  > "$WORK/detect_default_tail.tsv" 2>/dev/null || fail "detect with the default --tail-prob failed"
if ! strip_comments "$WORK/detect_default_tail.tsv" | awk -F'\t' '
  NR == 1 { next }
  $10 != "NA" && ($10 + 0 < 0 || $10 + 0 > 0.05) { bad = 1 }
  END { exit bad ? 1 : 0 }'; then
  fail "detect default --tail-prob kept a row above 0.05"
fi
n_all="$(strip_comments "$WORK/detect_probes.tsv" | awk 'NR>1' | wc -l | tr -d ' ')"
n_cut="$(strip_comments "$WORK/detect_default_tail.tsv" | awk 'NR>1' | wc -l | tr -d ' ')"
[ "$n_cut" -le "$n_all" ] || fail "default --tail-prob reported more rows than --tail-prob 1"

if "$GDIFF" detect --tail-prob 0 -l 500 "$refused_query" "$refused_ref" >/dev/null 2>&1; then
  fail "detect accepted --tail-prob 0"
fi
if "$GDIFF" detect --thresholds 0.2 0.2 -l 500 "$refused_query" "$refused_ref" >/dev/null 2>&1; then
  fail "detect accepted duplicate --thresholds"
fi

echo "PASS: detect"

# -- Phase 9: packed query equivalence ----------------------------------------
echo "=== Phase 9: packed query equivalence ==="
while read -r name; do
  "$GDIFF" detect $DETECT_OPTS "genomes/${name}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
    -o "$WORK/packed_${name}.tsv" >/dev/null 2>&1 || fail "packed detect failed for ${name}"
  GDIF_ASCII_QUERY=1 "$GDIFF" detect $DETECT_OPTS "genomes/${name}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
    -o "$WORK/ascii_${name}.tsv" >/dev/null 2>&1 || fail "ASCII detect failed for ${name}"
  strip_comments "$WORK/packed_${name}.tsv" > "$WORK/packed_${name}.data"
  strip_comments "$WORK/ascii_${name}.tsv" > "$WORK/ascii_${name}.data"
  cmp -s "$WORK/packed_${name}.data" "$WORK/ascii_${name}.data" ||
    fail "packed and ASCII detect differ for ${name}"
done < genome_names.txt
echo "PASS: packed query equivalence"

"$GDIFF" detect -t 1 $DETECT_OPTS "genomes/${first_query}.fna.gz" "$WORK/merged.gs" \
  -o "$WORK/wave_t1.tsv" >/dev/null 2>&1 || fail "detect wave with -t 1 failed"
"$GDIFF" detect -t 2 $DETECT_OPTS "genomes/${first_query}.fna.gz" "$WORK/merged.gs" \
  -o "$WORK/wave_t2.tsv" >/dev/null 2>&1 || fail "detect wave with -t 2 failed"
strip_comments "$WORK/wave_t1.tsv" > "$WORK/wave_t1.data"
strip_comments "$WORK/wave_t2.tsv" > "$WORK/wave_t2.data"
cmp -s "$WORK/wave_t1.data" "$WORK/wave_t2.data" || fail "detect wave changed output with thread count"
echo "PASS: ref x contig wave determinism"

# -- Phase 10: intervals are reported as their cores by default -----------------
# Every row is the core of its merged interval, so it must lie inside the corresponding --flanking
# row of the same sequence and lane; trimming can only shorten or collapse calls, never add rows.
echo "=== Phase 10: core trimming ==="
CORE_DETECT_OPTS="-l 500 --hdist-th 4 --sample-size 100 --thresholds 0.02 0.3 --tail-prob 1"
"$GDIFF" detect $CORE_DETECT_OPTS --flanking "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
  > "$WORK/detect_full.tsv" 2>/dev/null || fail "detect --flanking failed"
"$GDIFF" detect $CORE_DETECT_OPTS "genomes/${first_query}.fna.gz" "$WORK/sketches/${first_ref}.gs" \
  > "$WORK/detect_trim.tsv" 2>/dev/null || fail "detect (core) failed"
has_records "$WORK/detect_trim.tsv" || fail "detect (core) produced no records"

if ! awk -F'\t' '
  FILENAME == ARGV[1] {
    if ($0 ~ /^#/ || $1 == "seq") next
    k = $1 SUBSEP $6 $7
    a[k, ++n[k]] = $2; b[k, n[k]] = $3
    next
  }
  $0 ~ /^#/ || $1 == "seq" { next }
  {
    k = $1 SUBSEP $6 $7; ok = 0
    for (i = 1; i <= n[k]; ++i)
      if ($2 >= a[k, i] && $3 <= b[k, i] && ($3 - $2 + 1) <= (b[k, i] - a[k, i] + 1)) { ok = 1; break }
    if (!ok) bad++
  }
  END { exit bad ? 1 : 0 }
' "$WORK/detect_full.tsv" "$WORK/detect_trim.tsv"; then
  fail "a detect core row is not inside a --flanking row of the same sequence and lane"
fi
n_core="$(strip_comments "$WORK/detect_trim.tsv" | awk 'NR>1' | wc -l | tr -d ' ')"
n_flank="$(strip_comments "$WORK/detect_full.tsv" | awk 'NR>1' | wc -l | tr -d ' ')"
[ "$n_core" -le "$n_flank" ] || fail "core trimming added detect rows"
# Default -b 3 rounds -l 500 up to 504 k-mers, so a reported core spans at least that many bases
# once the k-mer window is converted to coordinates.
if ! strip_comments "$WORK/detect_trim.tsv" | awk -F'\t' 'NR>1 && ($3 - $2 + 1) < 504 { bad=1 } END { exit bad ? 1 : 0 }'; then
  fail "a detect core was shorter than the rounded -l window"
fi
strip_comments "$WORK/detect_trim.tsv" | head -n 1 | grep -q "p_tail" ||
  fail "detect core changed the header"
echo "PASS: detect core"

# -- Summary -------------------------------------------------------------------
echo ""
if [ "$FAIL" -ne 0 ]; then
  echo "=== REGRESSION FAILED ==="
  exit 1
fi
echo "=== ALL REGRESSION TESTS PASSED ==="
