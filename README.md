# gdiff

`gdiff` estimates how sequence distance varies along a genome without alignment.
It compares a query sequence against a reference sketch and uses a pseudo-likelihood model to estimate distances and find unusually close or divergent regions.

Analysis scripts and datasets from the paper are available in [gdiff-analyses](https://github.com/bo1929/gdiff-analyses).

The same sketch supports three analyses:

- `dist`: randomly sample windows and estimate distances; summarize the sample into a genome-wide estimate.
- `roll`: estimate local distances in sliding windows -- very fast!
- `map`: map intervals with distances that deviate from the rest of the genome (e.g., horizontal transfers).

## Installation

Requires a C++17 compiler (clang or GCC), Make, and zlib.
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
`name<TAB>path` entries. Relative entries resolve from the list's directory.

### Pairwise & genome-wide distance comparison

```bash
gdiff dist ref_A.gds ref_B.gds -o distances.tsv
gdiff dist combined.gds -o all_pairs.tsv
gdiff dist ref_A.gds ref_B.gds --output-samples -o samples.tsv
```

Two sets compare every sketch in A against every sketch in B. Omitting B compares all pairs within A. Each sketch needs sampled windows. `--list-a` and `--list-b` accept lists of container paths. A positional container fills the next set without a list.

The default output has one row per pair: the reconciled distance `d`; the unfiltered median, mean and highest window distance per direction (`d_median_ab`, `d_median_ba`, `d_mean_ab`, ...); and window counts.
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

`-l 500` sets the minimum interval and background window in k-mers. Lengths round up to whole bins of `2^b` k-mers for `-b b` and must span at least two bins. gdiff samples query windows against each reference and fits a gamma background with a point mass at the distance floor. If the fit is rejected, gdiff skips the reference and writes `# skipped<TAB>reference<TAB>reason`.

Each level `pi` is a one-sided tail probability: it places a lower threshold at the `pi` quantile and an upper threshold at the `1 - pi` quantile of the fitted background (no division by 2). The default levels are `0.01 0.001 0.0001`; smaller levels select more extreme tails. To use more permissive levels or sample more background windows:

```bash
gdiff map query.fasta reference.gds -l 500 --levels 0.05 0.01 0.005 --sample-size 1000 -o intervals.tsv
```

For the stringent default levels, `--sample-size 1000` provides more background support for the fitted tails. Model thresholds outside the valid distance range are dropped, as is a lower threshold that falls inside the point mass at the distance floor. The thresholds that were used, and any that were dropped with the reason, are listed before the records as tab-separated comment lines:

```
# threshold<TAB>reference<TAB>low|high<TAB>distance<TAB>pi
# dropped<TAB>reference<TAB>low|high<TAB>distance<TAB>pi<TAB>reason
```

To skip threshold detection entirely, give distance cutoffs directly:

```bash
gdiff map query.fasta reference.gds -l 500 --thresholds 0.02 0.3 -o intervals.tsv
```

Each cutoff becomes one lane, up to eight. `--thresholds` excludes `--levels`. gdiff still samples the background for `d_null` and the p-value columns, and reports `nan` for `pi`. Cutoffs must lie strictly between `1e-7` and `0.4999999`. gdiff warns when a cutoff is at or below the estimable floor or above `d_ceiling`.

On each side, the most extreme level claims intervals first; later levels search the remaining gaps. Use `--independent-levels` to enumerate each level separately, allowing overlapping calls. A container with multiple references produces results for each reference.

### Inspect or merge sketches

```bash
gdiff info reference.gds
gdiff merge ref_A.gds ref_B.gds -o combined.gds
```

`info` reports sketch parameters and stored window counts. `merge` requires compatible configurations, including the same bucket layout and `--keep-seq` setting. With one input, it copies the container. `sketch`, `merge`, and `info` also accept their original `-i` forms.
