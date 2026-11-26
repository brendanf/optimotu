# optimotu: Agent Onboarding

This document is for agents working inside the `optimotu` package repository.
It focuses on package-level architecture and maintenance conventions.

## 1) What `optimotu` is responsible for

`optimotu` is the algorithmic core for clustering and threshold optimization.
It provides:

- distance computation backends (`wfa2`, `edlib`, `ksw2`, `gasal2`, `hamming`, `usearch`, etc.)
- single-linkage clustering across many thresholds
- threshold optimization against known taxonomy
- clustering quality metrics (MCC, ARI, AMI, FMI, FM, etc.)

This package is intentionally lower-level than `optimotu.pipeline`.

## 2) Key module layout

- `R/config.R`
  - user-facing config objects for distance, clustering, thresholds, and
    parallel behavior
- `R/seq_distmx.R`
  - distance matrix/search entry points and backend dispatch
- `R/seq_cluster.R`
  - sequence clustering entry points and method dispatch
- `R/optimize_thresholds.R`
  - threshold optimization and measure-based selection
- `R/confusion_matrix.R`, `R/fmeasure.R`, `R/util.R`
  - metric internals and shared utilities

Native code:

- `src/`
  - performance-critical C/C++ implementations
  - distance workers, clustering algorithms, generators, and glue via Rcpp
  - R package builds define `OPTIMOTU_R` (`src/Makevars`). `Makevars` does
    not set `-march` and does not pass `-mavx512*` or ARM flags.
    GitHub Actions appends `-march=native -mtune=native` in the user
    Makevars (`~/.R/Makevars`, or `Makevars.ucrt` on Windows) to
    `CFLAGS`, `CXXFLAGS`, and `CXX11FLAGS` through `CXX23FLAGS`.
    `CXX_STD=CXX17` compiles C++ from `CXX17FLAGS`; on Windows that is
    not `CXXFLAGS`. `+=` is applied after `Makeconf`, so that `-march`
    wins. `MAKEFLAGS` and `PKG_*FLAGS` are not used for this:
    `R CMD check` treats `CFLAGS` / `CXXFLAGS` set there as overrides of
    the user/site settings. On Windows those same lines also append
    `-Wa,-muse-unaligned-vector-move`. Rtools passes `-mstackrealign`,
    and the x64 ABI only guarantees 16-byte stack alignment; GCC still
    emits aligned ymm/zmm moves (`vmovdqa`), which fault. The assembler
    encodes those as unaligned moves. Unix jobs do not add that flag.
    CRAN and local builds do not get those flags. The nvcc recipe does
    not read them.
    `src/Makevars.win` lists the same units as `configure` (top-level
    sources, `WFAligner.cpp`, `edlib.cpp`, WFA2 library C files, and the
    four ksw2 affine files). It does not recurse into `src/GASAL2`;
    those host sources include a Linux CUDA path and are not part of the
    CPU build. Hamming uses a word-major one-versus-many stripe
    (`src/hamming_stripe.cpp`): `OPTIMOTU_HAMMING_KERNEL` 3 AVX-512
    `VPOPCNTDQ`, else 2 AVX2, else 4 NEON, else 1 scalar.
    `optimotu_hamming_use_stripe()` is false for the scalar kernel, so a
    default Windows Rtools build (`-msse2`, no AVX) and any other build
    whose compiler does not enable AVX or NEON score pairwise. Actions
    runners use `-march=native`, so they get the AVX or NEON kernel when
    the host CPU has it.
    On AVX2, AVX-512, and NEON, `ignore_gaps` is the `pdistB` stripe
    (AND+popcount over all packed words). Internal gaps
    (`ignore_gaps = FALSE`) use that `pdistB2` stripe only on AVX2 /
    AVX-512; scalar and NEON keep pairwise `pdistB2`. Pair leftovers
    and `pdistB2_gap` stay on the pair path.
    Amino-acid identity width is
    `OPTIMOTU_AA_KERNEL` 4 AVX-512BW-64, else 3 AVX2-32, else 2
    SSE2/NEON-16, else 1 scalar.     Unequal ranges with
    `ignore_gaps = FALSE` use windowed columns on AVX2 / AVX-512;
    SSE2/NEON fall back to the scalar loop. Weighted `dist_aa()` uses AVX-512
    `VPERMI2PS` over the 32-float profile row, AVX2 gather of 8, else
    scalar.     `dist_evo()` stores the likelihood grid for one residue pair
    contiguously and adds that row with SIMD (8 doubles on AVX-512, 8
    floats converted on AVX2, 2 doubles on SSE2/NEON). Newton refinement
    hoists `exp(λ t)` once per iteration, in SIMD across a batch of
    targets. One pass over the 20 eigenvalues produces the value and
    both derivatives, and four residue pairs are dotted before their
    score divisions. `OPTIMOTU_AA_SCALAR_ONLY` forces
    the scalar AA loops. The v7 image appends
    `-march=native -mtune=native` from `etc/Makevars.site` when its native
    compiler block is active. All R / Rcpp / R API use must be wrapped in
    `#ifdef OPTIMOTU_R`. Core algorithms keep a pure C++ entry (standard
    types / `SequenceView`) so a standalone C++ library or non-R wrappers
    remain possible. Dual factories in
    `src/config.h` (C++ types first, Rcpp config overloads under
    `OPTIMOTU_R`) are the pattern to copy.
  - `src/SequenceView.h` is an R-free non-owning view of sequence bytes;
    `sequence_views_from_r()` (R-only) aliases R `CHARSXP`s without copying.
  - `src/MemoryBudget.h` provides best-effort accounting for clustering-owned
    allocations (including Hamming packed sequences), plumbed through
    `config.*`, `MultipleClusterAlgorithm.*`, `seq_cluster.cpp`,
    `cluster_run.cpp`, and the cluster workers. Exceeding the budget raises
    `MemoryBudgetExceeded`, which surfaces in R as an error whose message
    begins `clustering memory budget exceeded`.
    `clustering_memory_budget_mb = "auto"` (non-default, Linux only) sets
    that budget to 80% of `MemAvailable`, capped by remaining cgroup memory
    when a limit is set (`R/memory_budget.R`). Other platforms error.
  - `SingleClusterAlgorithm::write_threshold_row()` fills one threshold's
    cluster-assignment vector without an `n x m` matrix. Tree and SLINK use
    this in `optimize_thresholds()` so the result matrix is never allocated.
  - `optimize_thresholds()` reorders sequences into lexical taxonomy order
    (ranks, then ID) before clustering so Hamming/`AllPairGenerator` merge
    tiles see taxa as contiguous index blocks. Permutation is of character
    vector entries only (no CHARSXP copy). Skipped for
    `dist_file(by_name = FALSE)`.
  - `optimize_thresholds()` requires unique `taxonomy[[id_col]]` for every
    distance method. Name-keyed clustering (`dist_file()`, `dist_usearch()`,
    and the by-name `ClusterWorker` / MCA name maps) also rejects duplicate
    sequence names and repeated members inside one `which` subset; those
    used to leave a `NO_CLUST` permutation slot and segfault on
    `write_threshold_row()`.
  - After `min_refseq` filtering, `optimize_thresholds()` collapses
    byte-identical sequences that agree on every `ranks` column, then
    weights MCC/RI/ARI/FMI/MI/AMI/FM by multiplicity so metric values
    match the unreduced data. Applied when `min(thresholds) >= 0` and
    `max(thresholds) > 0`; skipped for `dist_file()`. Memory batching
    uses the dereplicated `n_cluster` / remapped `seq_index`.
  - `optimize_thresholds(seq_names = ...)` overrides FASTA/index header names
    for the taxonomy join after materialization (annotated SINTAX-style
    headers). Same length/order as `seq_idx` when subsetting.
  - `MultipleClusterAlgorithm::make_child()` builds tile/copy children
    without holding the parent MCA mutex for the whole construction; only
    `children.push_back` is locked so `parallel_merge` tile init can run
    concurrently (per-subset `make_child` locks remain).
  - All-pairs DistWorkers (`seq_distmx`) and DistClusterWorkers share
    `src/tile_pairs.h` (`for_each_tile_pair` /
    `for_each_assigned_tile`): nested index ranges over
    `AllPairGenerator` / `BipartitePairGenerator` tiles (not per-pair
    `PairGenerator++` for dense tiles; sparse generators still fall
    back to `++`). `AllPairGenerator::Builder` uses a square of
    `n_blocks = ceil(sqrt(subproblems))` blocks: diagonal tiles plus
    each rectangle split into two equal-work pieces (`n_blocks^2`
    tiles). After construction, tiles are ranked by index-range
    midpoint gap (closer blocks first; diagonals gap 0) and placed
    in bit-reversal slots so TBB `auto_partitioner` starts heavy
    tiles at dyadic interval origins rather than leaving the
    slowest tile in a leftover wave. `for_each_assigned_tile`
    walks `[begin, end)`;
    `DistClusterWorker::run()` / `DistWorker::run()` launch
    `parallelFor(0, n_tiles, grain=1, n_threads)` so idle threads can
    steal, or `gpu_run_tiles()` when the method wants CUDA and a device
    is visible (`src/gpu_tile.cpp`: one pump thread per GPU, workers
    pinned to that device's NUMA node). `parallel_config$subproblems` is a first-class field
    (`parallel_merge()` / `parallel_concurrent()`); `NULL` uses
    `default_subproblems(threads, dist_method)`: Hamming/USEARCH/`aa`/`evo`
    the square nearest `4 * threads`, alignment methods (`wfa2`,
    `edlib`, `ksw2`, `hybrid`, `gasal2`) the best-filled square up to
    `4 * threads`. Explicit values are `max(threads,
    subproblems)` then squared. DistWorker thread count is capped at
    `min(requested, n_generators)` like DistClusterWorker. Split
    cluster workers use `max_relevant_local` / `apply_local` on mapped
    tile children; Hamming batches R interrupt checks.
  - `clust_prim()` grows an MST with Prim on each all-pairs tile
    (complete or bipartite) and Kruskal-unions those trees in a
    binary tournament (last arriving thread merges). Amino-acid Prim
    scores the live outside set with the position-major kernels
    (identity / weighted SIMD above).     Hamming Prim uses the word-major
    stripe when `optimotu_hamming_use_stripe()` is true (`ignore_gaps`
    on AVX2 / AVX-512 / NEON, and `pdistB2` on AVX2 / AVX-512). Scalar
    Prim stays pairwise. `pdistB2_gap` and alignment methods stay
    pairwise. Multi-subset `optimize_thresholds()` /
    `seq_cluster(..., which = ...)` errors (Prim grow order cannot
    share a streamed pair). Use for single-subset `seq_cluster()`.
    Concurrent Prim with `threads > 1` errors;
    `parallel_concurrent(1)` is remapped to the merge/split worker so
    Prim can grow.
  - `clust_slink()` still runs sequential SLINK on each tile (and on
    the single-thread root). With `parallel_merge` / distmx shards,
    each tile submits its pointer-representation MST into a
    per-subset Kruskal tournament (`src/kruskal_tournament.h`, shared
    with Prim). Leaves are sorted on submit; internal nodes merge the
    two sorted lists. The parent keeps the unioned MST for
    `write_to_matrix()`, `write_threshold_row()`, and `as_hclust()`.
    Tiles missing a subset submit an empty leaf. MCA subset
    `finalize()` is serial (`wait()` on the tournament).
  - `output_type = "hclust"` builds a `stats::hclust` tree.
    Tree export walks internal nodes only; tips are allocated with
    `first_child == nullptr` and are not merges. Matrix and index
    export reads the sequence-major membership matrix
    (`seq * m + threshold`) as an MST. SLINK exports its pointer
    edges, skipping the self-link root and links at `Lambda >= m`.
    Components that never join are linked strictly above `dmax` and
    any real join height, so `cutree()` on the threshold grid matches
    the cluster matrix.
  - `MultipleClusterAlgorithm` pair updates use per-sequence routes
    `(subset, local index)` and intersect those lists. Tile children
    store shard-local indices, so `apply_pair` calls `apply_local`
    without `fwd_map` / `tile_subset_locals` lookups. Adjacent
    sequences with the same membership share one interned list. The
    MCA mutex is not held during `apply_pair`; subset algorithms lock
    themselves.
  - `dist_wfa2()` match is a non-negative bonus. All WFA2 factories
    (`create_*_worker`, `pairwise_alignment`) negate it before
    constructing `WFAligner`. Low-level `cigar_wfa2_*` / `align_wfa2_*`
    still take WFA2-native match (`<= 0`); the R wrappers negate.
    `validate_wfa_penalties()` in `src/config.cpp` checks the negated
    penalties on the main thread before any parallel region.
  - The `optimotu` fork of WFA2-lib includes upstream `main` through
    v2.3.6. `commons.c` is not linked. C sources are compiled with
    `-include optimotu_wfa_shim.h` (`PKG_CFLAGS` only): `stderr` is a
    `FILE*` opened on `/dev/null`, and `exit` is `optimotu_wfa_fail`,
    which `longjmp`s to a C trampoline in `WFAligner.cpp`. Wavefront
    and backtrace storage exhaustion return `WF_STATUS_OOM`.
    `StatusOOM` and that jump set `optimotu_wfa_fatal_flag`; workers
    stop, and the main thread calls `Rcpp::stop` after the join.
    `StatusMaxStepsReached` stays a soft miss. The shim is not part of
    the upstream-shaped `embedder-safety` branch.
  - KSW2 (`Ksw2Aligner`) always sets `KSW_EZ_RIGHT` so score ties
    right-align gaps and, on mismatch-vs-indel ties, prefer the longer
    more-match CIGAR used by WFA2. Not an R option.
  - Constrained WFA2 uses `wfa_identity_bound()` (`src/wfa_identity_bound.h`)
    for the diagonal band and `setMaxAlignmentSteps` cap. The cap is the
    maximum affine/dual-affine score of any CIGAR with identity distance
    at most the threshold, so it stays sound when penalties are not
    edit-shaped. Derivation: `docs/wfa-identity-score-bound.md`. Catch
    tests live in `src/test-wfa_identity_bound.cpp`.
  - Optional `dissimilarity = "score"` on `dist_wfa2()` / `dist_edlib()` /
    `dist_ksw2()` / `dist_hybrid()` and `align()` converts the optimal
    alignment score to substitution-equivalent units
    (`src/score_dissimilarity.h`) and skips traceback unless CIGAR or
    gapstats are requested. Score banding (`wfa_score_bound`) is a
    substitution-budget bound and must not reuse the identity band.
  - Windows LLP64: `unsigned long` is 32-bit, so WFA2 packed match-extend
    must use `__builtin_ctzll` on `uint64_t` (not `ctzl`), and WFA2
    debug `fprintf` of `uint64_t` memory sizes must use `PRIu64` rather
    than `%lu`. Discarded `if constexpr` else branches must
    `static_assert(always_false_v<span>)` (`src/alignment_enums.h`);
    `static_assert(span != span)` is a tautological-compare warning
    under Rtools GCC.

## 3) Public API surface (high-impact functions)

Core exported API families include:

- config helpers:
  - `dist_config()` + `dist_wfa2()`, `dist_edlib()`, `dist_ksw2()`, `dist_gasal2()`, `dist_hamming()`,
    `dist_aa()`, `dist_evo()`, `dist_usearch()`, `dist_file()`, `dist_hybrid()`
  - `optimotu_cuda()` is true when this build linked CUDA and a device
    is visible. `OPTIMOTU_CUDA` is set by `configure` when it finds an
    `nvcc` whose CUDA major version the driver accepts (`nvidia-smi`);
    a default `/usr/local/cuda` newer than the driver is skipped.
    nvcc's host stub for each `__device__` function calls `exit`.
    `src/Makevars` renames that symbol to
    `optimotu_nvcc_device_stub_exit` in the `.cu` objects only
    (`src/cuda_host_stub.cpp`), so the compiled-code check still
    sees `exit` from any other object.
    `dist_evo()` GPU tiles fall back to the CPU Newton path with no
    message. `dist_gasal2()` errors without a CUDA build or device.
    GASAL2 is score-only on the GPU. Edit penalties (match 0, linear
    equal sub/indel) keep match cost 0 and use Edlib for identity
    traceback; affine costs keep the KSW2 `+1` match map and KSW2
    traceback. One process uses every visible GPU
    (`OPTIMOTU_CUDA_DEVICES`); Grace/host threads pin to that device's
    NUMA node (`src/gpu_tile.cpp`).
  - `translate_aligned()` for HMM A2M nucleotides before `dist_aa()` and
    `dist_evo()`
  - `clust_config()` + `clust_tree()`, `clust_matrix()`, `clust_index()`,
    `clust_slink()`, `clust_prim()`
  - `threshold_config()` + `threshold_uniform()`, `threshold_set()`,
    `threshold_lookup()`
  - `parallel_config()` + `parallel_concurrent()`, `parallel_merge()`,
    `parallel_hierarchical()`
- execution:
  - `seq_distmx()`, `seq_cluster()`, `closed_ref_cluster()`, `distmx_cluster()`
- optimization and scoring:
  - `optimize_thresholds()`, `calc_taxon_thresholds()`,
    `calc_subtaxon_thresholds()`, `find_best_threshold()`,
    `calculate_cluster_measures()`
  - `optimize_thresholds(return_curves = TRUE)` adds a `curve` list
    column of named numeric quality-vs-threshold values per optimum.

When changing behavior, prioritize preserving these interfaces unless the user
explicitly requests API changes.

## 4) Typical edit zones

- tune backend behavior or defaults:
  - `R/config.R`
- adjust clustering or distance dispatch:
  - `R/seq_cluster.R`, `R/seq_distmx.R`
- change optimization logic:
  - `R/optimize_thresholds.R`
- change native algorithm behavior/performance:
  - `src/*.cpp`, `src/*.h`

## 5) Testing workflow

- Unit tests are in `tests/testthat/`.
- Native code changes should be validated with relevant tests touching altered
  paths (distance, clustering, thresholding, metrics).
- `test-seq_cluster_parallel.R` now includes larger (~25 sequence) synthetic
  correctness coverage (including `clust_tree`, `clust_slink`, and parallel
  modes), plus backend distance consistency checks for close pairs.
- `test-seq_cluster_hclust.R` checks `output_type = "hclust"` for
  `clust_tree()`, `clust_slink()`, `clust_index()`, and `clust_matrix()`,
  including the single-thread tree path that used to segfault on tips.
  `cutree()` at the threshold grid must match `output_type = "matrix"`.
- `test-seq_cluster_multi.R` checks that clustering several overlapping
  subsets in one `seq_cluster()` call matches clustering each subset on its
  own, including crossing (non-nested) subsets, `parallel_merge()`, and
  `parallel_concurrent()` with multiple threads.
  `test-seq_cluster_parallel.R` builds overlapping subsets in a fixture but
  only calls `seq_cluster(..., which = TRUE)`, so it does not cover this.
- Multi-subset `parallel_merge()` tile children keep their own pair
  routes (shard-local indices) and share names/subset tables via
  `tile_routing_parent`. Subset shards (tree/matrix/index/SLINK) use
  `subset_tile_fwd_map()` intersection children sized to `|subset ∩ tile|`.
  Parent-subset-local ids are the rank of each sequence in global input
  order; `write_to_matrix()` / `as_hclust()` permute back to the original
  `which` order. Tree/matrix and SLINK merge intersection shards are
  covered in `test-seq_cluster_multi.R`, including shuffled `which` and
  crossing subsets with `parallel_merge(2)`.
- `MappedClusterAlgorithm` intersection constructors bind `Surrogate` to
  `this->fwd_map` (not the ctor parameter) so merge forwards stable parent
  indices.
- `ClusterSLINK` defers allocation: leaf instances hold the SLINK pointer
  representation; merge parents keep a Kruskal tournament and never
  allocate Pi/Lambda/M. `finalize()` on a prepared parent is `wait()`.
  `distmx_cluster()` single-matrix merge must call `algo->finalize()` after
  the worker (same as `seq_cluster()` / multi) so the tournament finishes.
  Root `MultipleClusterAlgorithm::finalize()` waits each subset serially.
  Tile children still `finish_remaining()` so SLINK completes its last
  iteration. Tree, matrix, and index inherit the empty `finalize()`.
- `estimate_bytes(n, role, n_tiles)` takes `ClusterInstanceRole::Leaf` or
  `Parent`. SLINK leaf instances use `n * 8 * 4` bytes; Prim leaves use
  `24n`. A merge/hierarchical parent is a Kruskal tournament
  (`kruskal_tournament_estimate_bytes`): `2 * next_pow2(T)` nodes,
  `T` leaf forests of `n` edges, `T/2` in-flight `kruskal_union`
  scratch buffers, and one final MST. `T` is `n_blocks^2` for square
  merge tiles or `threads` for hierarchical (`T = 1` if unknown).
  Tree/matrix/index ignore `role` / `n_tiles`.
- `estimate_subset_memory_mb()` mirrors native `estimate_bytes()` (tree/SLINK
  `O(n)`, matrix/index `O(nm)`). Merge with `threads = 1` matches concurrent
  (one leaf instance; SLINK allocates pointer arrays only). With more threads,
  merge is one Kruskal parent plus leaf-sized tile shards for SLINK/Prim.
  `include_result = TRUE` adds `4nm` for tree/SLINK only;
  `optimize_thresholds()` does not need this for tree/SLINK because it scores
  via `write_threshold_row()` instead of materializing the result matrix.
  Batch planning keeps a running integer sequence union (`seq_index` from
  `summarize_by_rank()`) and adds Hamming packed-sequence bytes for that
  union (not the sum of subset sizes) when `dist_hamming()` is used, or
  packed amino-acid bytes via `estimate_aa_packed_mb()` for `dist_aa()` and
  `dist_evo()`;
  it does not call `unique(unlist(seq_id))` per candidate step.
- `summarize_by_rank()` reuses interned CHARSXPs (no `std::string` ID copies)
  and returns `seq_index` (1-based row indices in the taxonomy) alongside
  `seq_id`. `optimize_thresholds()` passes those indices into clustering
  batches so remapping avoids `match()` on sequence names.
- `test-optimize_thresholds_stream.R` checks that row-wise cluster IDs match
  `write_to_matrix()`, and that streaming optima match
  `seq_cluster()` + `find_best_threshold()`, including duplicate thresholds
  and shuffled `which` order. `return_curves = TRUE` is checked against
  `calculate_cluster_measures()` on the cluster matrix.
- Interrupt regression coverage for `seq_cluster()` lives in
  `test-seq_cluster_interrupt.R` and is environment-guarded (opt-in) to avoid
  flaky default CI runs.
- Header changes do not trigger recompiles, because `R CMD INSTALL` tracks only
  `.cpp` timestamps. After editing anything in `src/*.h`, remove the package's
  own objects (`rm -f src/*.o src/optimotu.so`, keeping the `WFA2-lib/`,
  `edlib/`, and `ksw2/` submodule objects) before rebuilding, or you can get link errors or
  silently stale code.
- Git submodule commits are pinned in `tools/submodule-pins` and fetched by
  `tools/fetch-submodules.sh` from `configure` / `configure.win`. GitHub
  source tarballs (`remotes`, `renv`, `pak`) omit submodule contents, and
  `remotes` also shallow-clones each submodule's default branch, which is
  not the `optimotu` branch of `src/WFA2-lib` or `src/edlib`. After moving
  a submodule pointer, update the pin and its digest
  (`sh tools/fetch-submodules.sh --print-digests`). `configure.ac` no
  longer records those commits via `m4_esyscmd`. Pin lines are matched
  after stripping a trailing CR, because a Windows checkout may store
  `tools/submodule-pins` with CRLF. `.gitattributes` keeps that file
  and `*.sh` as LF.
- Prefer running tests in the project container/environment used by the wider
  OptimOTU ecosystem, not only ad hoc local setups.

## 6) Documentation and style conventions

- Package docs use roxygen2 markdown style.
- Do not hand-edit `NAMESPACE` or `.Rd`; generate via roxygen2.
- Keep comments concise and technical; use them for intent and assumptions.
- Prefer `checkmate` for R argument checking (`assert_*` / `check_*`) instead
  of hand-rolled validation when checkmate covers the constraint
  (including `unique = TRUE`, types, lengths, and missingness).
- For non-trivial behavior changes, add/adjust tests with the same patch set.

## 7) Relationship to sister repos

- `optimotu_targets` orchestrates project-specific `targets` pipelines.
- `optimotu.pipeline` provides workflow glue and wrappers around this package.
- Changes in `optimotu` can propagate into both repos, especially when
  exported APIs or config semantics change.

## 8) Keep this file current

If changes alter architecture, API expectations, or testing conventions in this
document, update this file in the same task.

Common triggers:

- exported function additions/removals/renames
- config object semantic changes
- native backend behavior changes
- major test strategy changes
- shifts in repo responsibilities across the three-project ecosystem

When bumping `Version:` in `DESCRIPTION`, run `autoconf` in the package
root so the generated `configure` script embeds the new version
(`configure.ac` reads it from `DESCRIPTION` via `m4_include`). Skipping
this leaves `PACKAGE_VERSION` stale relative to `DESCRIPTION`.

## 9) Suggested reading order

1. `DESCRIPTION`
2. `R/config.R`
3. `R/seq_cluster.R`
4. `R/seq_distmx.R`
5. `R/optimize_thresholds.R`
6. `src/` files relevant to your task
7. matching `tests/testthat/` files
