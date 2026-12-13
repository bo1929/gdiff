# gdiff

`gdiff` estimates how sequence distance varies along a genome without alignment.
It compares a query sequence against a reference sketch and uses a pseudo-likelihood model to estimate distances and find unusually close or divergent regions.

Analysis scripts and datasets from the paper are available in [gdiff-analyses](https://github.com/bo1929/gdiff-analyses).

The same sketch supports three analyses:

- `dist`: randomly sample windows and estimate distances; summarize the sample into a genome-wide estimate.
- `roll`: estimate local distances in sliding windows -- very fast!
- `map`: map intervals with distances that deviate from the rest of the genome (e.g., horizontal transfers).

## Installation

Requires a C++20 compiler (clang or GCC), Make, and zlib.
libcurl is optional and enables URL input when available at build time.

```bash
git clone --recurse-submodules -j8 https://github.com/bo1929/gdiff.git
cd gdiff
make
./gdiff --help
```

Add the resulting `gdiff` binary to your `PATH` to use the commands below.

## Demo

The [demo walkthrough](demo/) introduces `sketch`, `dist`, `roll`, and `map` with commands you can run one at a time.

## Usage

Text reports go to stdout by default. Use `-o FILE` to save a report or `-o -` for stdout.

Text tables are tab-separated with a header row; comment lines start with `#` and are ignored by parsers. Coordinates are 1-based and inclusive. Missing values are `NA`; numbers use five significant digits. Every text report starts with two provenance lines (`# invocation:`, `# version:`). All other metadata lines share `# kind<TAB>reference<TAB>values...`; a global line uses `-` as its reference. Positional tables start with `seq start end L`, where `L` is the source sequence length; `dist --output-samples` is the one positional table without `L`. In strand-aware interval tables, `strand` is the absolute orientation (`+`/`-`) and `C` is `1` when that strand is the query's closer strand, `0` otherwise, and `NA` when the sequence-level comparison is unavailable.

### Sketch a reference

```bash
gdiff sketch reference.fasta -o reference.gds
```

Sketches use canonical k-mers by default (`k=23`, `w=23`, `h=9`, `--frac 0.5`) and store up to 500 sampled windows of 333 k-mers for `dist`.
Use `-l 0` to omit the windows if you only need `map` or `roll`.

Multiple genomes can share one container. Each input file becomes a separate sketch:

```bash
gdiff -t 8 sketch ref_A.fasta ref_B.fasta ref_C.fasta -o combined.gds
```

FASTA and FASTQ files can be gzip-compressed. Use `--input-list FILE` for paths or
`name<TAB>path` entries. Relative paths resolve from the working directory.

### Pairwise & genome-wide distance comparison

```bash
gdiff dist ref_A.gds ref_B.gds -o distances.tsv
gdiff dist combined.gds -o all_pairs.tsv
gdiff dist ref_A.gds ref_B.gds --output-samples -o samples.tsv
```

Two sets compare every sketch in A against every sketch in B. Omitting B compares all pairs within A. Each sketch needs sampled windows. `--list-a` and `--list-b` accept lists of container paths. A positional container fills the next set without a list.

The default output has one row per pair: the reconciled distance `d`; the number of windows behind that mean (`n`); the unfiltered median, mean and maximum window distance per direction (`d_median_ab`, `d_median_ba`, `d_max_ab`, ...); and the number of windows with a valid distance in each direction (`n_ab`, `n_ba`). `n_ab` and `n_ba` count windows before the likelihood-ratio filter; `n` is the number of reconciled windows actually used for `d`.
`--output-samples` reports individual windows in both directions.
Distance is on the `1 - ANI/100` scale.

### Estimate local distances through a sliding window
A standard sliding window view:
```bash
gdiff roll query.fasta reference.gds -l 1000 -s 200 -o windows.tsv
```

Use `-l` for the window length in k-mers and `-s` for the step in bases. The step defaults to `-l`. Only full windows are reported.
Make sure to use multi-threading if you have resources available.

### Find outlier intervals

```bash
gdiff map query.fasta reference.gds -l 500 -o intervals.tsv
```

`-l 500` sets the minimum interval and background window in k-mers. Lengths round up to whole bins of `2^b` k-mers for `-b b` and must span at least two bins. gdiff samples query windows against each reference and fits a gamma background with a point mass at the distance floor. If the fit is rejected, gdiff skips the reference and writes `# skipped<TAB>reference<TAB>query<TAB>reason` (the query field is `-` for a reference-level skip).

Each level `pi` is a one-sided tail probability: it places a lower threshold at the `pi` quantile and an upper threshold at the `1 - pi` quantile of the fitted background (no division by 2). The default levels are `0.01 0.001 0.0001`; smaller levels select more extreme tails. To use more permissive levels or sample more background windows:

```bash
gdiff map query.fasta reference.gds -l 500 --levels 0.05 0.01 0.005 --sample-size 1000 -o intervals.tsv
```

For the stringent default levels, `--sample-size 1000` provides more background support for the fitted tails. Model thresholds outside the valid distance range are dropped, as is a lower threshold that falls inside the point mass at the distance floor. The thresholds that were used, and any that were dropped with the reason, are listed before the records as tab-separated comment lines:

```
# threshold<TAB>reference<TAB>low|high<TAB>distance<TAB>pi
# dropped<TAB>reference<TAB>low|high<TAB>distance<TAB>pi<TAB>reason
# skipped<TAB>reference<TAB>query<TAB>reason
```

Every metadata line has the same shape: `# kind<TAB>reference<TAB>values...`. A line that applies to the whole table uses `-` as its reference.

To skip threshold detection entirely, give distance cutoffs directly:

```bash
gdiff map query.fasta reference.gds -l 500 --thresholds 0.02 0.3 -o intervals.tsv
```

Each cutoff becomes one lane, up to eight. `--thresholds` excludes `--levels`. gdiff still samples the background for `d_null` and the p-value columns, and reports `NA` for `pi`. Cutoffs must lie strictly between `1e-7` and `0.4999999`. gdiff warns when a cutoff is at or below the estimable floor or above `d_ceiling`.

On each side, the most extreme level claims intervals first; later levels search the remaining gaps. Use `--independent-levels` to enumerate each level separately, allowing overlapping calls. A container with multiple references produces results for each reference.

With `--core`, each merged interval is replaced by its core: the sub-interval where the oriented first derivative drops the most (the largest peak-to-trough decline). `start`/`end` and every derived column follow the core, so it can be shorter than `-l`; calls that collapse onto the same core are reported once.

### Detect interval and whole-sequence outliers

```bash
gdiff detect query.fasta reference.gds -l 500 --thresholds 0.02 0.3 -o detect.tsv
```

`-l` sets the minimum interval length. `--thresholds` uses explicit cutoffs; without it, `--probes` places automatic thresholds. Each threshold is enumerated over the whole query, so calls from different thresholds can overlap. `--tail-prob` filters rows by the fitted tail probability. Each reference writes `# bounds<TAB>reference<TAB>floor<TAB>ceiling` before its rows; those are the estimable model bounds. A whole-sequence call uses `threshold = NA`, `start = 1`, `end = L`, and reports the sequence-level distance and tail. `gvizz` recognizes `detect` tables as their own kind. With `--core`, each interval is replaced by its core, as in `map`.
