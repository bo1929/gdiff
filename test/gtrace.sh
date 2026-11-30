#!/usr/bin/env bash
set -euo pipefail

usage="usage: gtrace.sh [-o FILE.png|svg|pdf] [--ref NAME] [--seq NAME] [--region START END] [TABLE]"

die() {
  printf 'gtrace: %s\n' "$*" >&2
  exit 1
}

to_bp() {
  GTRACE_COORD="$1" awk 'BEGIN {
    s = tolower(ENVIRON["GTRACE_COORD"])
    if (s !~ /^([0-9]+(\.[0-9]*)?|\.[0-9]+)(b|bp|kb?|mb?)?$/) exit 1
    scale = s ~ /kb?$/ ? 1000 : (s ~ /mb?$/ ? 1000000 : 1)
    printf "%.0f\n", int(s * scale + 0.5)
  }'
}

OUT="" REF="" SEQ="" TABLE="" HAS_REGION=0 RSTART=0 REND=0
while [ $# -gt 0 ]; do
  case "$1" in
    -o) [ $# -ge 2 ] || die "$usage"; OUT="$2"; shift 2 ;;
    --ref) [ $# -ge 2 ] || die "$usage"; REF="$2"; shift 2 ;;
    --seq) [ $# -ge 2 ] || die "$usage"; SEQ="$2"; shift 2 ;;
    --region)
      [ $# -ge 3 ] || die "$usage"
      RSTART="$(to_bp "$2")" || die "bad coordinate '$2'"
      REND="$(to_bp "$3")" || die "bad coordinate '$3'"
      [ "$RSTART" -le "$REND" ] || die "invalid region '$2 $3'"
      HAS_REGION=1
      shift 3
      ;;
    -*) die "$usage" ;;
    *) TABLE="$1"; shift ;;
  esac
done

EXT=""
if [ -n "$OUT" ]; then
  EXT="$(printf '%s' "${OUT##*.}" | tr '[:upper:]' '[:lower:]')"
  case "$EXT" in png | svg | pdf) ;; *) die "-o must end in .png, .svg or .pdf" ;; esac
fi
command -v gnuplot > /dev/null 2>&1 || die "gnuplot not found"
[ -z "$TABLE" ] || [ -r "$TABLE" ] || die "cannot read $TABLE"

TMP="$(mktemp -d "${TMPDIR:-/tmp}/gtrace.XXXXXX")"
trap 'rm -rf "$TMP"' EXIT

GTRACE_REF="$REF" GTRACE_SEQ="$SEQ" GTRACE_TMP="$TMP" \
  awk -F'\t' -v OFS='\t' -v has_region="$HAS_REGION" -v rstart="$RSTART" -v rend="$REND" '
function is_number(s) {
  return s ~ /^[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$/
}
BEGIN {
  CONVFMT = OFMT = "%.10g"
  ref = ENVIRON["GTRACE_REF"]
  seq = ENVIRON["GTRACE_SEQ"]
  body = ENVIRON["GTRACE_TMP"] "/body.tsv"
  params = ENVIRON["GTRACE_TMP"] "/params.gp"
}
/^#/ {
  if ($1 == "# thresholds") {
    names = ""
    for (i = 2; i <= NF; i++) {
      if (!is_number($i)) { bad = "invalid threshold: " $i; exit 1 }
      names = names (i > 2 ? " " : "") $i
    }
    nth = NF - 1
  }
  next
}
!hdr++ {
  for (i = 1; i <= NF; i++) {
    col[$i] = i
    if ($i ~ /^h[0-9]+$/) nh++
    if ($i ~ /^C[0-9]+$/) { nl++; if (nl == 1) c1 = i }
    if ($i ~ /^[CS][0-9]+$/) rb[++nrb] = i
  }
  nrequired = split("seq reference start end n_valid h0 n_miss d_seq d_roll C1 S1", required, " ")
  for (i = 1; i <= nrequired; i++)
    if (!(required[i] in col)) { bad = "missing trace column: " required[i]; exit 1 }
  if (nth != nl) { bad = "the \"# thresholds\" line has " (nth + 0) " values, the table has " nl " lanes"; exit 1 }
  next
}
{
  if (ref == "") ref = $col["reference"]
  if ($col["reference"] != ref) next
  if (seq == "") seq = $col["seq"]
  if ($col["seq"] != seq) next
  if (("strand" in col) && $col["strand"] != "+") next
  if ($col["start"] !~ /^[0-9]+$/ || $col["end"] !~ /^[0-9]+$/) { bad = "invalid trace coordinates"; exit 1 }
  st = $col["start"] + 0
  en = $col["end"] + 0
  if (has_region && (en < rstart || st > rend)) next
  if (!n++) {
    xmin = st
    dseq = $col["d_seq"]
    if (dseq != "NA" && !is_number(dseq)) { bad = "invalid d_seq: " dseq; exit 1 }
    for (j = 1; j <= nrb; j++) off[j] = ($rb[j] == "NA" ? 0 : $rb[j])
  }
  xmax = en
  for (j = 1; j <= nrb; j++) if ($rb[j] != "NA") $rb[j] = $rb[j] - off[j]
  print > body
}
END {
  if (bad != "") { print "gtrace: " bad > "/dev/stderr"; exit 1 }
  if (!n) {
    print "gtrace: no rows for reference \"" ref "\", sequence \"" seq "\"" \
      (has_region ? " in " rstart "-" rend : "") > "/dev/stderr"
    exit 1
  }
  print seq "   vs   " ref
  print names
  print "xmin = " xmin "\nxmax = " xmax "\ndseq = " (dseq == "NA" ? "NaN" : dseq) > params
  print "c_start = " col["start"] "\nc_end = " col["end"] "\nc_valid = " col["n_valid"] "\nc_droll = " col["d_roll"] > params
  print "c_h0 = " col["h0"] "\nnh = " nh "\nc_c1 = " c1 "\nnl = " nl > params
}' < "${TABLE:-/dev/stdin}" > "$TMP/labels"

{
  IFS= read -r title
  IFS= read -r names
} < "$TMP/labels"

cat > "$TMP/plot.gp" << 'GP'
load ARG1
file = ARG2
out = ARG3
ext = ARG4
ttl = ARG5
names = ARG6

set datafile separator "\t"
set datafile missing "NA"
if (ext eq "png") { set terminal pngcairo size 2800,2260 fontscale 2 linewidth 2 dashlength 2 font "Sans,13" }
if (ext eq "svg") { set terminal svg size 1400,1130 font "Sans,13" }
if (ext eq "pdf") { set terminal pdfcairo size 10,8.07 font "Sans,13" }
if (out ne "") { set output out }
set termoption noenhanced

set border 3 lc rgb "#555555"
set tics nomirror textcolor rgb "#333333"
set grid lc rgb "#e4e4e4" lw 0.6
set key outside right top Left reverse samplen 1.5 spacing 1.15 font ",11"
set xrange [xmin:xmax]
set offsets 0, 0, 0, 0
set samples 2

cols = "#1f77b4 #d62728 #2ca02c #ff7f0e #9467bd #8c564b #e377c2 #7f7f7f"
class_cols = "#08306b #2171b5 #4292c6 #6baed6 #9ecae1 #c6dbef #deebf7 #f7fbff"
mid(a, b) = 0.5 * (a + b)
ncls = nh + 1

set multiplot layout 4,1 margins 0.093,0.82,0.063,0.954 spacing 0,0.045 title ttl font ",15"
set format x ""
set format y "%.3g"

set ylabel "distance"
set yrange [0:*]
plot file using (mid(column(c_start), column(c_end))):(column(c_droll)) with lines lw 1.4 lc rgb "#222222" title "d_roll", \
     (dseq == dseq ? dseq : NaN) with lines lw 1.2 lc rgb "#7f7f7f" title "d_seq", \
     for [j = 1:nl] real(word(names, j)) with lines dt 2 lw 1.4 lc rgb word(cols, j) title "t=".word(names, j)

unset yrange
set ylabel "C_t, cumulative\nfirst derivative"
plot 0 with lines lc rgb "#999999" lw 0.8 notitle, \
     for [j = 1:nl] file using (column(c_end)):(column(c_c1 + j - 1)) with lines lw 1.4 lc rgb word(cols, j) title "C_".word(names, j)

set ylabel "S_t, cumulative\nsecond derivative"
plot 0 with lines lc rgb "#999999" lw 0.8 notitle, \
     for [j = 1:nl] file using (column(c_end)):(column(c_c1 + nl + j - 1)) with lines lw 1.4 lc rgb word(cols, j) title "S_".word(names, j)

# Layer m is the running total of the first m columns (hd=0 .. hd=max, then misses), drawn from the
# tallest down so each lower layer paints over the one above it.
set format x "%.0f"
set xlabel "position (bp)"
set ylabel "k-mer fraction\nper bin"
set yrange [0:1]
plot for [m = ncls:1:-1] file using (mid(column(c_start), column(c_end))): \
       ((column(c_valid) > 0 ? 1.0 / column(c_valid) : NaN) * (sum [q = 1:m] column(c_h0 + q - 1))) \
       with filledcurves y1=0 lc rgb (m == ncls ? "#e6e6e6" : word(class_cols, m)) \
       title (m == ncls ? "miss" : sprintf("hd=%d", m - 1))
unset multiplot
if (out ne "") { unset output }
GP

output="$OUT"
case "$OUT" in "" | /*) ;; *) output="$PWD/$OUT" ;; esac
plot_args=(-c "$TMP/plot.gp" "$TMP/params.gp" "$TMP/body.tsv" "$output" "$EXT" "$title" "$names")
[ -n "$OUT" ] || plot_args=(-persist "${plot_args[@]}")
gnuplot "${plot_args[@]}"
[ -z "$OUT" ] || printf 'gtrace: wrote %s\n' "$OUT" >&2
