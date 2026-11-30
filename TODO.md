## Map / detection

* Measure how scanning many windows inflates calls at the default `--levels`, especially at the
  loosest levels on unedited genomes.
* The hurdle fit has no point mass at the ceiling (`UB = 0.5 - 1e-7`): on very divergent
  genomes the null median can sit at the cap.
* Optional direction control: a strand-aware reference always scores both strands and reports
  the selected one; there is no way to restrict the search to a single strand.
* Evaluate low-complexity masking and how to handle repeated hits in `map`.
* `hdist_th` should be clamped to `k - h` after a sketch load, with a warning, instead of being
  taken at face value from the command line (the lr encoding can only express `k - h`
  positions).
* Container loads should reject headers whose counts exceed the remaining file bytes before
  resizing (`nsketches` for the index, `nwins` for the window list).
* `map` runs the references of a container one at a time; only background sampling uses the
  thread pool. Concurrent references would need per-worker extractors and a serial sampler
  inside each worker (`ThreadPool::parallel_for` does not nest).

## roll

* Add `p`-values, FDR and the gamma fit to `roll` (see `NOTES.md`).

## Memory

* `Histogram::hist_v` and `u_v` store 64-bit prefix counts (40 of the ~65 bytes per bin at
  `--hdist-th 3`). Plain 32-bit counters wrap for a record past 2^32 k-mers; 64-bit checkpoints
  per block of bins with 32-bit offsets inside a block would stay exact at half the size.
* `map` has no low-memory or batched mode: the whole query is loaded (`QSeq` with
  `bpmax = uint64_max`) and each strand keeps its prefix histogram for every bin.
* Share the packed `skip_v` and the per-lane arrays (C, its prefix maxima and suffix minima)
  between the two extractors for a strand-aware query; the strands are extracted one at a time.
* `build_sketch`'s key-buffer reserve is sized from the first sequence only; a short first
  record in a large multi-FASTA causes repeated reallocations of `keys_v`.
* No peak-`IntExt`-bytes estimate and no `-b` recommendation warning.
* Revisit `MADV_DONTNEED` after each sketch load in `map`, `roll` and `dist`.

## Tests / regression

* Add direct unit tests for `RSeq::extract_mers` minimizer selection and deduplication, and for
  HyperLogLog cardinality estimates.
* Add an end-to-end `dist` estimate equivalence test for pooled and `--keep-seq` sketches.

## Behaviour worth knowing

* `dist` peak RSS tracks the total container bytes it touches (about 11 MB per genome at
  defaults), because Darwin ignores `MADV_DONTNEED` for file-backed pages. The pages are clean
  and reclaimable, so this degrades to re-reading rather than OOM, and on Linux the hint should
  actually bound it.
* A container stores a wall-clock timestamp, so two runs over the same input with the same
  `--seed` are not byte-identical. Tests therefore compare content (sampled window starts,
  retained k-mers) rather than bytes. Making the stamp optional would give fully reproducible
  containers.
