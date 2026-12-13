# Demo

Run these commands from the repository root after `make`. Inputs are bundled in `demo/data/`:

| Genome | Role |
|--------|------|
| `AG-899-N21` | Query genome |
| `AG-894-M23` | Same-species reference |
| `AG-893-E15` | Putative donor of the *phnCDEubiE* operon |

```bash
mkdir -p demo/output
```

## Sketch

Create reference and query sketches, including sampled windows for `dist`:

```bash
./gdiff sketch \
    demo/data/AG-894-M23_contigs.fasta.gz demo/data/AG-893-E15_contigs.fasta.gz \
    -o demo/output/references.gds

./gdiff sketch demo/data/AG-899-N21_contigs.fasta.gz \
    -o demo/output/query.gds
```

## Genome-wide distances: `dist`

```bash
./gdiff dist demo/output/query.gds demo/output/references.gds \
    -o demo/output/distances.tsv
```

Output: one row per query-reference pair; `d` is the genome-wide distance.

## Window distances: `roll`

```bash
./gdiff roll demo/data/AG-899-N21_contigs.fasta.gz demo/output/references.gds \
    -l 500 -s 500 -o demo/output/rolling_windows.tsv
```

Output: query coordinates and distance for each window against each reference.

`-l` sets the window length and `-s` the step; `-s < -l` makes windows overlap.

## Outlier intervals: `detect`

```bash
./gdiff detect demo/data/AG-899-N21_contigs.fasta.gz demo/output/references.gds \
    -l 500 --sample-size 500 -o demo/output/detect_intervals.tsv
```

Output: one row per interval and reference.
The column `threshold` is the cutoff the interval was found at, `side` is `low` or `high` relative to the whole-sequence distance (`d_seq`), `d` is the interval's own distance, and `p_tail` is its fitted tail probability.
Each reference also gets one whole-sequence row with `threshold = NA`, `side = -`, `start = 1`, `end = L`.

Look near **49,276-52,521 bp** on `AG-899-N21_NODE_6`: distances to the donor drop, while those to the same-species reference rise or have no estimate.
The closest `AG-893-E15` interval has `d ≈ 0.012`, about 18x lower than the whole contig (`d ≈ 0.214`).

To view the reported intervals:

```bash
python3 gvizz.py demo/output/detect_intervals.tsv --seq AG-899-N21_NODE_6 -o demo/output/detect_intervals.html
```

Assemblies are from the GORG dataset used in [gdiff-analyses](https://github.com/bo1929/gdiff-analyses).
