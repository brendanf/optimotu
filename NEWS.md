# optimotu development version

* Give a more informative error when attempting to use usearch 12 in
  for `dist_usearch()` or `seq_cluster_usearch()`. Usearch 12 is still not
  supported, because it lacks the `-calc_distmx` command.
* Fix segfault for some clustering methods when using `output_type = "hclust"`.
* Revert to previous Hamming algorithm on non-AVX platforms.
* Reject duplicate sequence IDs before name-keyed clustering. Duplicate
  IDs in `optimize_thresholds()` taxonomy, or in names passed to
  `dist_file()` / `dist_usearch()` / `distmx_cluster()`, now error
  instead of segfaulting after clustering when a subset listed the same
  name twice.
* Windows source builds compile the same C/C++ units as the Unix CPU
  build. GASAL2's CUDA host sources are no longer compiled; their
  headers include a Linux CUDA toolkit path.
* `seq_search(span = "extension")` no longer drops a pair whose length
  ratio is below `1 - threshold`. Global search still applies that
  screen.
* WFA out-of-memory and fatal aligner errors, including exhausted
  wavefront or backtrace storage, are reported as an R error. A pair
  that only hits the alignment-step cap is still a soft miss (distance
  1, empty CIGAR).
* Optional CUDA GPU backends for distance calculations, including `seq_search()`,
  `seq_cluster()`, `seq_distmx()`, and `optimize_thresholds()`. These methods are only
  compiled when CUDA tooling is available. Currently implemented methods are a
  GPU-accelerated version of `dist_evo()`, which is used when available but silently
  keeps the CPU path otherwise; and `dist_gasal2()` which is a GPU-only pairwise alignment method which supports edit distance, linear gap penalties, and affine gap penalities.
  `optimotu_cuda()` reports whether a device is usable.
* Add `dissimilarity = "score"` to `dist_wfa2()`, `dist_edlib()`,
  `dist_ksw2()`, `dist_hybrid()`, and `align()`. The default remains
  CIGAR identity `(L - M) / L`. Score mode converts the aligner's
  optimal score to substitution units of the same penalties and
  skips traceback unless a CIGAR or gap summary is requested.
  Constrained score banding uses a substitution-budget bound, not
  the identity band (`docs/wfa-identity-score-bound.md`).
* Add `dist_evo()` / `method = "evo"` for maximum-likelihood amino-acid
  divergence under an exchangeability model (`mtart`, `mtrev`, `mtmam`,
  `jtt`, `wag`, `lg`, a PAML file, or a literal matrix plus `pi`).
  The likelihood grid for one residue pair is contiguous, and each scan
  adds it with SIMD. Unsaturated pairs are refined with Newton steps.
  Each step evaluates the 20 spectral exponentials once, in SIMD across
  a batch of targets. The three eigenvalue dots for a residue pair share
  one pass, and four pairs are dotted before their score divisions. The method is available from
  `seq_distmx()`, `seq_search()`, `seq_cluster()`, and
  `optimize_thresholds()`, with the same fast subproblem rule as Hamming.
* Fix `dist_hamming(ignore_gaps = FALSE)`, which could give a wrong
  distance when an overlap ended on a multiple of 64 bases. The last
  64-base mask word was dropped, so those comparisons could come back
  as distance 1 or as a negative distance.
* Speed up Hamming (`ignore_gaps = TRUE`) and amino-acid identity with
  compile-time one-versus-many kernels (`OPTIMOTU_HAMMING_KERNEL` /
  `OPTIMOTU_AA_KERNEL`). On an
  AVX-512 HPC node, Hamming stripe vs `pdistB` at 128 / 512 targets was
  1.00x / 1.02x (scalar), 5.91x / 3.89x (AVX2), and 18.96x / 11.83x
  (AVX-512 `VPOPCNTDQ`); the AVX2/AVX-512 pair loop was 5.2–6.3x.
  Amino-acid identity vs the scalar column at those sizes was 11.7x /
  15.8x (AVX2-32) and 13.0x / 23.3x (AVX-512BW-64). Amino-acid with
  weight matrix was 4.2x / 4.3x (AVX2) and 8.4x / 12.5x (AVX512).
  On Grace NEON, Hamming vs `pdistB` was 1.47x / 1.38x and amino-acid
  identity vs scalar was 17.8x / 19.3x. Hamming Prim uses the
  word-major kernel when `ignore_gaps` is true. Scripts:
  `tools/bench_hamming_kernels.sh`, `tools/bench_neon_kernels.sh`.
* Add `dist_aa()` / `method = "aa"` for equal-length amino-acid (or
  translated nucleotide) distances in `seq_distmx()`, `seq_search()`,
  `seq_cluster()`, and `optimize_thresholds()`. Packed uint8 codes with
  position-major tiles; `seq_distmx(pairs=)` scores requested pairs.
  `aa` uses the fast Hamming/USEARCH `default_subproblems()` rule.
  `translate_aligned()` strips A2M lowercase insertions and translates
  with an NCBI genetic code.
* `parallel_merge()`, `parallel_concurrent()`, and
  `parallel_hierarchical()` accept `subproblems` (minimum all-pairs
  tiles). The default, `default_subproblems()`, is a square nearest
  `4 * threads` for Hamming/USEARCH and the best-filled square up to
  `4 * threads` for alignment methods. Explicit values below `threads`
  are raised to `threads`.
* All-pairs tiles are ordered so taxonomically close (typically slower)
  blocks start first under TBB, reducing the chance that the slowest
  tile is left for a leftover wave.
* `optimize_thresholds(return_curves = TRUE)` adds a `curve` list column
  of named numeric quality-vs-threshold vectors used to pick each
  optimum. The default remains a data frame of optima only.
* Clustering memory estimates for multi-thread `parallel_merge()` /
  `parallel_hierarchical()` SLINK and Prim now match the Kruskal merge algorithm.
* Add `clust_prim()`: single-linkage via Prim on each tile and a Kruskal
  binary merge (PINK-style). Multi-subset clustering
  (`optimize_thresholds()`, `seq_cluster(..., which = ...)`) errors;
  intended for single-subset `seq_cluster()`.
  `parallel_concurrent()` with more than one thread is not supported.
* Speed up the final merge step of `parallel_merge()` for SLINK.
* `optimize_thresholds()` collapses byte-identical reference sequences
  that share all rank labels before clustering, and weights cluster
  metrics by the dropped copies so reported values match the unreduced
  data. Collapse is skipped for `dist_file()` and for threshold grids
  that cannot merge distance-0 pairs (`min(thresholds) < 0` or
  `max(thresholds) == 0`).
* `dist_wfa2(match = a)` now treats `a` as a match bonus on
  `seq_distmx()`, `seq_search()`, and `pairwise_alignment()`, matching
  clustering and `align()` / `cigar_wfa2()`. Previously those paths
  passed `+a` into WFA2, which requires match `<= 0` and aborted when
  `a > 0`.
* KSW2 traceback always uses `KSW_EZ_RIGHT` so equal-score alignments
  prefer right-aligned gaps and, on mismatch-vs-indel ties, the longer
  more-match CIGAR used by WFA2.
* `seq_search()` with `dist_edlib()` or `dist_hybrid()` now supports
  `return_cigar` and `span = "extension"`, matching WFA2 and KSW2.
  Extension skips the global length screen so a short query can hit a
  prefix of a longer reference.
* `seq_search()` with `dist_usearch()` honors `return_cigar` (USEARCH
  `caln` as column `cigar`) and errors if `span = "extension"`.
* Fix `seq_search()` with `dist_file(by_name = FALSE)` so 0-based
  sequence indices are mapped to names (the distance table was read but
  not assigned).
* Constrained KSW2 `seq_search()` keeps a minimum band of 1 after an
  exact hit so later identical references are still reported, and
  extension alignments pass the shorter sequence first with enough
  bandwidth for the length difference.
* `is_placeholder()` no longer rejects the valid genus Nonea. (#6, @vmikk)
* `seq_distmx` DistWorkers now walk the same tiled
  `AllPairGenerator` / `BipartitePairGenerator` partition as clustering
  (instead of a row-wise triangle formula). Thread count is capped at
  the number of tiles, matching DistClusterWorker. Alignment cluster
  backends (Edlib / WFA2 / KSW2 / Hybrid) share the nested tile visitor
  with Hamming (`src/tile_pairs.h`).
* Fix a heap-buffer-overflow in Hamming `seq_search()` when query or
  reference sequences contain lowercase insertions.
* Fix an off-by-one error with character `seq_id`s in the results from
  `seq_distmx()`.

# optimotu 0.10.0

* Fix over-counting of aligned/prealigned sequences in multithreaded clustering.
* `prealign_config(method = "sneakysnake")` now emits a deprecation warning
  and then errors.
* `optimize_thresholds()` gains optional `seq_names` so callers can join
  taxonomy to annotated FASTA/index inputs whose headers are not bare
  `seq_id` values (for example SINTAX `id;tax=...`). When set, these IDs
  replace header-derived names after sequences are materialized and must
  match `taxonomy[[id_col]]` as a set. For `dist_file(by_name = TRUE)`
  the distance matrix must be keyed by the same IDs.
* Add `dist_ksw2()` / `method = "ksw2"` distance and alignment backend based on
the [KSW2](https://github.com/lh3/ksw2) dynamic-programming library (Suzuki–
Kasahara / minimap2). Supports global and extension alignment, optional
dual-affine gaps, and banded search via the shared identity-feasibility
helpers. Vendored as git submodule `src/ksw2`.
* Constrained WFA2 alignments use an identity-feasible affine (or dual-affine)
score cap instead of the edit-distance `maxd1` limit. The diagonal band is
unchanged. See `docs/wfa-identity-score-bound.md`.
* Fix a segfault in multi-threaded `dist_wfa2()` clustering: sequence lookup
used tile-local pair indices instead of global `i0`/`j0`, so offset and
bipartite tiles indexed out of range. Single-thread runs were unaffected
(one full-range tile).
* Speed up Hamming merge/concurrent clustering by eliminating virtual
calls, and by checking R interrupts in batches rather than every pair.
* `MultipleClusterAlgorithm::make_child()` no longer holds the parent mutex
for the full tile/child construction. Construction runs unlocked (subset
locks and the memory budget tracker still protect their own state); only
registration into `children` is locked, so `parallel_merge` workers can
initialize tiles concurrently.
* `optimize_thresholds()` reorders reference sequences into lexical taxonomy
order (`ranks`, then the ID column) before clustering so merge-mode
`AllPairGenerator` tiles hit fewer taxonomic subsets. Only the character
vector pointers are permuted (CHARSXP contents are not copied). Reordering
is skipped for `dist_file(by_name = FALSE)`.
* Speed up `optimize_thresholds()` prework at large scale: batch memory
planning keeps a running integer sequence union (O(subset size) per add)
instead of repeated `unique(unlist(seq_id))`, `summarize_by_rank()` reuses
interned CHARSXPs and returns a `seq_index` column, and each clustering
batch remaps subsets via integer indices rather than `match()` on names.
* Reduce R-to-C++ sequence copies on the clustering path: sequences are viewed
as non-owning `SequenceView`s (no `std::string` byte copy),
`optimize_thresholds()` materializes `refseq` once and each batch / multi-subset
`seq_cluster()` call restricts to the union of sequences in `which`, and
`optimize_thresholds()` passes 0-based integer subset membership into C++ so
subset ID strings are not re-copied. Hamming `PackedSequenceSet` bytes are
included in the clustering memory budget and batch planner.
* `optimize_thresholds()` no longer materializes the `n x m` integer cluster
matrix for tree and SLINK clustering. Quality measures are scored from
on-the-fly threshold rows, so peak memory follows clustering-owned state
rather than `4nm` extra integers per subset.
* Fix `seq_cluster()` with multiple overlapping `which` subsets so each subset
matches clustering that subset on its own.
* Fix a crash with parallel concurrency for multiple subset clustering with Hamming distance.
* Add argument `clustering_memory_budget_mb` to `seq_cluster()` and
`optimize_thresholds()`, which places a best-effort budget on the memory used by
clustering-owned native structures in multi-subset mode. This bounds clustering
allocations only, not total process memory. The default (`NULL`) leaves behavior
unchanged.
* `clustering_memory_budget_mb = "auto"` (Linux only) sets that budget to 80% of
swap-free available memory (`MemAvailable`), capped by remaining cgroup quota
when a limit is set. Non-Linux platforms error.
* `optimize_thresholds()` now recovers from clustering memory exhaustion instead
of failing outright. When a budget is set, it plans memory-aware batches of
subsets, and on budget overflow retries with fewer threads, then with more pair
subproblems, then by splitting the batch, controlled by the new arguments
`retry_on_memory_exhaustion`, `retry_split_strategy`, `retry_reduce_threads`,
`retry_min_threads`, `retry_overpartition`, and `retry_subproblem_factor`.
* `parallel_merge()` split workers now create tile-local clustering shards via
  `make_child(pair_generator)`, reducing peak memory. Multi-subset
  (`MultipleClusterAlgorithm`) tile children share parent routing tables and
  size each subset shard to `|subset ∩ tile|` for tree, matrix, index, and
  SLINK. Sequences are clustered in global-among-subset order so SLINK sees
  increasing indices from tile pair generators; returned matrices and `hclust`
  labels follow the original `which` order. Split workers finalize each tile
  shard before merging so SLINK can finish its last iteration. The parent
  algorithm remains full-size. `clust_slink()` leaf instances allocate SLINK
  pointer arrays; merge parents cache child MST edges and replay them through
  SLINK at finalize (no delegate tree). With one thread, merge matches
  concurrent and the root holds only the SLINK arrays.
* The clustering memory estimator for `parallel_merge()` now accounts for
  tile-local shard size (`1 + threads * (2 / n_tiles)`) rather than assuming
  each thread holds a full-size copy. With one thread, merge uses the same
  scale as concurrent. Per-subset estimates follow native `estimate_bytes()`:
  tree and SLINK scale with `n_seq` only, while matrix and index scale with
  `n_seq * n_thresholds`. SLINK leaf instances (concurrent, or merge with one
  thread) use a smaller coefficient; multi-thread merge parents use
  `SLINK + 16 n T` for the merge-cache peak. Optional `include_result`
  adds the `n x m` integer output for tree/SLINK.
* Fix `seq_cluster()` failing with `invalid sequence index` when clustering
multiple subsets via `which` with `parallel_merge()`, for subsets whose sequences
are not a prefix of the full input.

# optimotu 0.9.7

* Top-level functions `seq_search()`, `seq_cluster()` and `seq_distmx()` now
support `fastqindexr` index objects as sequence inputs, along with optional `file`
and `seq_idx` arguments.

# optimotu 0.9.6

* Fix incorrect behavior in `seq_cluster()` and `distmx_cluster()` when
clustering filtered subsets (for example via `which`), which could otherwise
produce out-of-bounds errors or deadlocks.
* Improve error handling in `seq_cluster()` and `distmx_cluster()` by rejecting
unsupported merge paths for ordering-sensitive clustering methods (including
`clust_slink()`), instead of allowing incorrect merge behavior.
* Implement a new method to divide distance + cluster calculations among
threads.
* Improve speed of cluster set verification in `optimize_thresholds()`.
* Fix errors resulting from race conditions.
* Fix handling of very small (size 0 ot 1) input data for `seq_cluster()`,
`seq_distmx()`, and `seq_search()`.
* Fix race conditions in parallel distance matrix calculations which return CIGAR
or gap statistics.
* Fix tile-count calculation used for parallel pair-generation planning, which
improves workload partitioning in large `seq_cluster()` and `seq_distmx()` runs.
* Fix `seq_cluster()` hangs in some parallel workflows.
* Improve interrupt handling during long clustering runs.

# optimotu 0.9.5

* Fix a bug in which default cluster thresholds are calculated incorrectly when
the optimized thresholds are not given as fractional distances (as opposed to,
e.g., percent identity).
* Fix use of `id_col` to specify a non-default column name for sequence IDs in
the `taxonomy` argument to `optimize_thresholds()`.

# optimotu 0.9.4

* Fix parameterization of WFA2-lib with single or dual gap-affine penalties.
* Fix a bug in `optimotu()` that caused it to fail when using non-default ranks.
* Fix a bug which caused `seq.cluster()` to fail for certain combinations of
arguments.
* Add functions `cigar_wfa2()` and `cigar_edlib()` to return CIGAR (compressed
idiosyncratic gapped alignment report) strings using WFA2 and edlib.
* Add argument `return_cigar` to `seq_search()` to return the CIGAR strings for
the best match. This is only supported for WFA2 and edlib searches.
* Add argument `span` to `seq_search()`, which is also only relevant for WFA2
and edlib searches.  The default, "global", aligns the entire query sequence
to the target sequence.  "extension" does not penalize gaps at the 3' end of
either sequence for WFA2, and does not penalize gaps at the 3' end of the longer
sequence for edlib.
* Fix a bug in `optimotu()` which led to an error when supplying sequences as an
`XStringSet` object.
* The SneakySnake library has been removed from the OptimOTU code base, because
of license incompatibility.
* Configuration objects (from `dist_config()`, `threshold_config()`,
`parallel_config()`, etc.) now have a `$call` member, allowing them to be
updated with `update.default()`.
* `closed_ref_cluster()`, formerly an internal method to `optimotu()` is now
exported for stand-alone use.
* `calc_taxon_thresholds()` and `calc_subtaxon_thresholds()` now interpret a
`taxon_table` where `all(is.na(taxon_table$seq_id))` as though it had zero rows;
this is because `targets` sometimes needs something to branch over.
* Fix a bug in `select_sequence()` when the sequence is in the form of a
fasta/fastq file.
* Update `seq_distmx_wfa2()` and `seq_distmx_kmer()` for compatibility with
changes introduced in 0.9.0.
* `seq_distmx()` is a new unified function to calculate a sparse distance
matrix using various methods as defined by `dist_config()`. Earlier functions
`seq_distmx_edlib()` and `seq_distmx_wfa2()`, as well as the new
`seq_distmx_hamming()`, are now shortcuts to call `seq_distmx()` with the
appropriate configuration. Because the output format of these functions has
changed, this is a potentially a breaking change.  Note that `seq_dist_kmer()`
is still retained, and the old `seq_distmx_wfa2()` is retained and renamed
`seq_distmx_prealign()`, because their functionality is not (yet) available in
`seq_distmx()`.

# optimotu 0.9.3

* Allow integer-ish arguments (e.g., `3`) to various arguments for
  `dist_config()`, instead of only actual integers (e.g., `3L`).

# optimotu 0.9.2

* Fix a bug when passing input files without specifying sequence names to
  `seq_search()`.

# optimotu 0.9.1

* Fix a bug in which `dist_hamming(ignore_gaps=FALSE)` was not followed
* Fix compilation errors in 0.9.0 on Mac.

# optimotu 0.9.0

* Compilation in Windows is now working in at least some circumstances (GitHub
Actions tests)
* Update to WFA2-lib v2.3
* New interface to `align()`, which now takes a `method` argument to choose
  WFA2-lib or Edlib for alignment. This may break old code, because the
  naming of the arguments for gap penalties has changed. Also note that linear
  gap penalties are now specified using `gap_extend` (the new version of
  `extend`) instead of `gap_open` (the new version of `gap`).
* `seq_cluster()` now allows integer values for `verbose`, and produces very
  verbose output with `verbose=2`.
* Added top-level user function `optimize_thresholds()` to optimize thresholds
  across ranks for a set of taxonomically identified reference sequences.
  `calculate_cluster_measures()` calculates multiple clustering quality measures
  for pre-calculated clusters and returns them in a tidy `data.frame`, suitable
  for plotting with `ggplot2::ggplot`.
* Added `clean_taxonomy()`, backed by `is_placeholder()` to remove common 
  placeholder names (such as "*_sp", "*_incertae_sedis", "uncultured *", etc.) from
  a taxonomy table.  This is recommended before using `optimize_thresholds()`.
* Fixed a bug when using `seq_cluster()` or `distmx_cluster()` with a
  `which` argument that is a list (i.e. simultaneous clustering of subsets).
* `clust_tree()` now has arguments `verbose` and `test` to control verbosity
  and whether to run verification tests during clustering. Tests slow down
  clustering, especially at `test = 2`.
* changed the gap open penalties in `seq_cluster_usearch()` to open=0 (was 1)
  for consistency with edlib and the defaults for WFA2.
* add `seq_search()`, which supports all the same distance calculation options
  as `seq_distmx()` and `seq_cluster()`, but returns only the best match(es) for
  each query sequence.
* Added `optimotu()`, a top-level function to run the OptimOTU clustering
  phase, starting from taxonomically identified sequences and the thresholds
  produced by `optimize_thresholds()`.
* Added `dist_file()` to read a distance matrix from a file.

# optimotu 0.8.1

* Fix compilation in Linux/Mac

# optimotu 0.8.0

* Unify the interface of `seq_clust()` and `seq_clust_usearch()`; `seq_clust()`
now accepts the `which` argument, and delegates to `seq_clust_usearch()` via the
new `dist_usearch()` helper.

# optimotu 0.7.0

* Introduce functions to calculate pairwise distances and output a distance
matrix.  These use edlib and WFA2 for pairwise alignment, and optionally do
"prealignment" filters to reduce the number of full alignments that must be
performed, using EdLib, WFA2 in edit-distance mode, SneakySnake, or a Kmer
filter. The functions are `seq_distmx_edlib()` (EdLib, no filter);
`seq_distmx_wfa2()` (WFA2 alignment, optional WFA2 edit distance filter);
`seq_distmx_snsn()` (WFA2 alignment, SneakySnake filter);
`seq_distmx_kmer()` (WFA2 alignment, Kmer distance filter);
`seq_distmx_hybrid()` (SneakySnake filter, which routes to EdLib or WFA2
alignment depending on predicted distance).  In a future version these will
be combined into a single function with options for different methods
* Introduce `seq_clust()` function, which calculates pairwise sequence distances
followed by clustering.  Options for sequence distance calculation include
published libraries edlib and WFA2, as well as fast Hamming distance calculation
based on code in ProtaxA. Filters are not yet implemented.
* Add SLINK as a clustering method for `seq_clust()`, `distmx_clust()`, and
`distmx_clust_usearch()` with `cluster_slink()`.  This classic method is optimal
when the distances can be guaranteed to be calculated in order.


# optimotu 0.6.5

* Fixed incorrect end-of-file behavior in `distmx_cluster()` which caused
occasional errors when clustering in parallel.

# optimotu 0.6.4

* Fixed incorrect bounds checking in `confusion_matrix()` and `fmeasure()` which
led to occasional index-out-of-bounds errors or segmentation faults (and
presumably some incorrect results).

# optimotu 0.6.3

* Fixed bug which caused an error when using named thresholds with subset
clustering.

# optimotu 0.6.2

* Fixed missing images in README.
* Fixed bugs which cause methods "index" and "tree" to fail in rare cases.
* Removed (internal) buffering for parallel cluster algorithms; this improves
concurrency when clustering subsets (with argument "which").

# optimotu 0.6.1

* Added error checking to detect possible infinite loops in "tree" algorithm.

# optimotu 0.6.0

* New backend C++ code unifies methods for various algorithms for clustering
based on a distance matrix.  All of these are now accessed through one
user-visible function, `distmx_cluster()`.
* Added a new "index"ed matrix clustering method, which is the default for
`distmx_cluster()`.
* Some options which were previously only available for the "tree" clustering
method (i.e., hclust output and subset clustering with the "which" option) are
now available for the "matrix" clustering method, as well as the new "index"
method.
* Speed of the "matrix" clustering method has been improved.
* All clustering methods can be run in three multithreaded modes, controlled by
the option "parallel_config". The "concurrent" mode uses read-write locks on the
data structure to ensure that only one thread writes at the same time. The
"merge" mode keeps separate copies of the data structure, which are merged once
the full input has been processed.  The "hierarchical" mode uses several
copies of the data structure, each of which is operated on a small number of
threads in "concurrent" mode; the different copies are then merged as in "merge"
mode. The benefits of parallel processing for a sparse distance matrix stored
in a file or read from a pipe are fairly minor, since only one thread can read
from the input at a time.
* `threshold_config()` and helpers have a "thresh_names" argument.  These names
are used as rownames in clustering output matrices. This behavior was previously
only implemented in `seq_clust_usearch()`.
* Test builds now work on Windows and OSX in addition to Linux.

# optimotu 0.5.1

* Fix bug which prevented installation on systems without gproftools installed.

# optimotu 0.5.0

* Dramatically improve speed of `adjusted_mutual_information()`, while also
 avoiding numerical underflows.
* Add documentation of clustering quality metrics.

# optimotu 0.4.4

* Fix even more bugs which caused `usearch_single_linkage()` to fail when argument
 'which' was a list.

# optimotu 0.4.3

* Fix additional bugs which caused `usearch_single_linkage()` to fail when argument
 'which' was a list.

# optimotu 0.4.2

* Fix a bug which caused `usearch_single_linkage()` to fail when argument
 'which' was a list.
* Fix a bug in `rand_index()`, `adjusted_rand_index()`,
  `matthews_correlation_coefficient()`, `fowlkes_mallow_index()` which caused
  them to fail when called directly on a cluster matrix instead of on the
  output of `confusion_matrix()`.

# optimotu 0.4.1

* Fix typo in new `fmeasure()` implementation.

# optimotu 0.4.0

* New functions to calculate additional clustering quality metrics:
  `mutual_information()`, `adjusted_mutual_information()`, `confusion_matrix()`,
  `rand_index()`, `adjusted_rand_index`, `matthews_correlation_coefficient()`,
  `fowlkes_mallow_index()`.
* `fmeasure()` now accepts the same matrix representation of clusters as the
  other clustering algorithms (and which is the output of `single_linkage()`).
  This representation leads to much faster computation, but the old
  representation is also still supported.

# optimotu 0.3.0

* `single_linkage()` and `usearch_single_linkage()` now allow explicit threshold
  specifications which are non-decreasing, instead of strictly increasing.

# optimotu 0.2.5

* More bug fixes
* `usearch_single_linkage()` now checks for the presence of `usearch`.

# optimotu 0.2.4

* bug fix

# optimotu 0.2.3

* Bug fix

# optimotu 0.2.2

* Bug fix

# optimotu 0.2.1

* Bug fix

# optimotu 0.2.0

* Added a `NEWS.md` file to track changes to the package.
* Fixed bug when some preclusters are empty.
* **BREAKING CHANGE**: former functions `single_linkage_pool()`,
  `single_linkage_multi()` and `single_linkage_matrix_thread()` are now combined
  in `single_linkage()`, with the argument `method="tree"` for the 'pool' and
  'multi' (with `which`) version, and `method="matrix"` for the 'matrix_thread'
  version. The names of some arguments have also changed (e.g. `dmin` ->
  `thresh_min`).
* Instead of arguments `thresh_min`, `thresh_max`, and `thresh_step`,
  `single_linkage()` can now alternatively take the argument `thresholds`, to
  explicitly define the desired thresholds.  This is slightly slower in cases
  where the desired thresholds are evenly spaced, but allows more flexibility
  when they are not.
* Added function `usearch_single_linkage()` which calculates a distance matrix
  between DNA sequences using the external program usearch, and then clusters
  the result with `single_linkage()`.

# optimotu 0.1.0

* First numbered version
