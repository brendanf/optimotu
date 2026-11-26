expect_hclust_matches_matrix <- function(hc, mat, h, info) {
  testthat::expect_s3_class(hc, "hclust")
  n <- ncol(mat)
  testthat::expect_identical(nrow(hc$merge), n - 1L, info = info)
  testthat::expect_identical(length(hc$height), n - 1L, info = info)
  testthat::expect_identical(length(hc$order), n, info = info)
  testthat::expect_identical(sort(hc$order), seq_len(n), info = info)
  testthat::expect_identical(hc$labels, colnames(mat), info = info)
  testthat::expect_false(is.unsorted(hc$height), info = info)
  if (n < 2L) {
    return(invisible(NULL))
  }
  testthat::expect_identical(nrow(mat), length(h), info = info)
  cut <- stats::cutree(hc, h = h)
  if (is.null(dim(cut))) {
    cut <- matrix(cut, nrow = 1L)
  } else {
    cut <- t(cut)
  }
  testthat::expect_identical(dim(cut), dim(mat), info = info)
  for (r in seq_len(nrow(mat))) {
    fa <- as.integer(factor(cut[r, ], levels = unique(cut[r, ])))
    fb <- as.integer(factor(mat[r, ], levels = unique(mat[r, ])))
    testthat::expect_identical(
      fa,
      fb,
      info = paste(info, rownames(mat)[[r]])
    )
  }
}

cluster_both <- function(
  seq,
  dist_config,
  threshold_config,
  clust_config,
  parallel_config
) {
  args <- list(
    seq = seq,
    dist_config = dist_config,
    threshold_config = threshold_config,
    clust_config = clust_config,
    parallel_config = parallel_config,
    verbose = FALSE
  )
  mat <- do.call(
    seq_cluster,
    c(args, list(output_type = "matrix"))
  )
  hc <- do.call(
    seq_cluster,
    c(args, list(output_type = "hclust"))
  )
  list(mat = mat, hc = hc)
}

testthat::test_that("hclust export handles empty and singleton inputs", {
  threshold_cfg <- threshold_set(c(0.1, 0.2))
  empty <- seq_cluster(
    seq = character(0),
    seq_id = character(0),
    dist_config = dist_hamming(),
    threshold_config = threshold_cfg,
    clust_config = clust_tree(),
    parallel_config = parallel_concurrent(1L),
    output_type = "hclust",
    verbose = FALSE
  )
  testthat::expect_s3_class(empty, "hclust")
  testthat::expect_identical(nrow(empty$merge), 0L)
  testthat::expect_identical(length(empty$height), 0L)
  testthat::expect_identical(length(empty$order), 0L)

  seq_one <- c(seq1 = "ACGTACGTACGT")
  for (clust_config in list(
    clust_tree(),
    clust_slink(),
    clust_index(),
    clust_matrix()
  )) {
    out <- cluster_both(
      seq = seq_one,
      dist_config = dist_hamming(),
      threshold_config = threshold_cfg,
      clust_config = clust_config,
      parallel_config = parallel_concurrent(1L)
    )
    expect_hclust_matches_matrix(
      out$hc,
      out$mat,
      c(0.1, 0.2),
      clust_config$method
    )
  }
})

testthat::test_that("tree hclust export matches the matrix on the reported call", {
  seqs <- c(
    s1 = "ACGTACGTACGT",
    s2 = "ACGTACGTACGA",
    s3 = "GGGGGGGGGGGG"
  )
  out <- cluster_both(
    seq = seqs,
    dist_config = dist_wfa2(),
    threshold_config = threshold_uniform(0, 0.4, 0.1),
    clust_config = clust_tree(),
    parallel_config = parallel_concurrent(1L)
  )
  # Same grid as UniformDistanceConverter::inverse: from + i * by.
  h <- 0 + (seq_len(nrow(out$mat)) - 1L) * 0.1
  expect_hclust_matches_matrix(out$hc, out$mat, h, "wfa2 tree")
})

testthat::test_that("hclust export matches the matrix for each clusterer", {
  seqs <- c(
    s1 = "AAAAAAAAAA",
    s2 = "AAAAAAAAAA",
    s3 = "AAAAAAAATT",
    s4 = "CCCCCCCCCC",
    s5 = "CCCCCCCCCG"
  )
  threshold_cfg <- threshold_set(c(0, 0.1, 0.2, 0.5))
  clust_configs <- list(
    clust_tree(),
    clust_slink(),
    clust_index(),
    clust_matrix()
  )
  parallel_configs <- list(
    parallel_concurrent(1L),
    parallel_merge(2L)
  )
  for (clust_config in clust_configs) {
    for (parallel_config in parallel_configs) {
      info <- paste(
        clust_config$method,
        parallel_config$method,
        parallel_config$threads
      )
      out <- cluster_both(
        seq = seqs,
        dist_config = dist_hamming(),
        threshold_config = threshold_cfg,
        clust_config = clust_config,
        parallel_config = parallel_config
      )
      expect_hclust_matches_matrix(out$hc, out$mat, c(0, 0.1, 0.2, 0.5), info)
    }
  }
})
