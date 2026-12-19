# gdiff

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25419478.svg)](https://doi.org/10.5281/zenodo.25419478)

`gdiff` estimates how sequence distance varies along a genome without alignment and provides summaries in different modalities.
The same sketch supports three analyses:

- `dist`: randomly sample windows and estimate distances; summarize the sample into a genome-wide estimate (i.e., ANI).
- `roll`: estimate local distances in sliding windows -- very fast!
- `detect`: find "outlier" intervals on the query with distances that deviate from the rest of the genome (e.g., horizontal transfers).

Under the hood, a pseudo-likelihood model estimates sequence distances, comparing a query sequence against a reference sketch.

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

The [demo walkthrough](demo/) walks through `sketch`, `dist`, `roll`, and `detect` on three microbial genomes with a previously documented horizontal transfer.

## Usage

Text reports are written to `stdout` by default. Use `-o FILE` to save a report or `-o -` for `stdout`.
Text tables are tab-separated with a header row; lines starting with `#` are comments.
Reported coordinates are 1-based and inclusive.

### Sketch a reference

```bash
gdiff sketch reference.fasta -o reference.gds
```

Sketches use canonical *k*-mers by default (`k=23`, `w=23`, `h=9`, `--frac 0.33`) and store a random sample of 500 windows of 333 *k*-mers for `dist`.
Use `-l 0` to omit the windows if you only need `detect` or `roll`; in this case the resulting sketch will be smaller.

Recommended: `--frac 0.33 -k 23` for `dist` and `--frac 1.00 -k 23 -w 24` for `roll` and `detect`; these are only suggestions, any sketch works for any analysis.

Multiple genomes can share one container. Each input file becomes a separate sketch:

```bash
gdiff -t 8 sketch ref_A.fasta ref_B.fasta ref_C.fasta -o all_refs.gds
```

FASTA and FASTQ files can be gzip-compressed.
You can use `--input-list FILE` to specify a list of paths or paths with associated IDs (`name<TAB>path`).
Relative paths resolve from the working directory.

### Pairwise & genome-wide distance comparison

```bash
gdiff dist ref_A.gds ref_B.gds -o distances-AxB.tsv
gdiff dist all_refs.gds -o distances-all_pairs.tsv
gdiff dist ref_A.gds ref_B.gds --output-samples -o distance_samples-AxB.tsv
```

Two sets compare every sketch in A against every sketch in B.
Omitting B compares all pairs within A; `--list-a` and `--list-b` accept files with paths.
The sketch must be built with sampled windows (`-l` > 0, the default).

The default output has one row per pair: mainly the reconciled distance `d` and the number of windows behind that mean (`n`).
It also reports the unfiltered median, mean and maximum window distance per direction (`d_median_ab`, `d_median_ba`, `d_max_ab`, ...), and the number of windows with a valid distance in each direction (`n_ab`, `n_ba`). `n_ab` and `n_ba` count windows before the likelihood-ratio filter.
If `--output-samples` is given, the output contains individual window distances in both directions.
Distance is on the `1 - ANI/100` scale.

### Estimate local distances through a sliding window

A standard sliding window view:
```bash
gdiff roll query.fasta reference.gds -l 1000 -s 200 -o window_distances.tsv
```

Use `-l` for the window length in k-mers and `-s` for the step in bases. The step defaults to `-l`. Coordinates are based on the query.
Make sure to use multi-threading if you have resources available.

### Detecting outlier intervals

```bash
gdiff detect query.fasta reference.gds -l 500 -o outlier_intervals.tsv
```

Use `-l` to set the minimum interval length.
Outliers are based on thresholds, which are determined using `--probes` (automatic placement, the default) or `--thresholds` (explicit distance cutoffs, one per value).
Use `--tail-prob` to filter rows by the fitted tail probability; a lower cutoff keeps only stronger outliers. Each interval is trimmed to its core (where the first derivative drops the most) unless `--flanking` is given.

## Benchmarking

- [Benchmarking tree reconstruction accuracy on EvANI datasets using NJ*](https://github.com/bo1929/EvANI-gdiff-benchmarking)
- [Analysis of SAGs from GORG-Tropics and DIGS simulations](https://github.com/bo1929/GORG-gdiff-analysis)
- [*Heliconius* hybridization analysis](https://github.com/bo1929/heliconius-gdiff-analysis)
- [ZOMBI2 Benchmarking](https://github.com/bo1929/hgt-gdiff-benchmarking)
