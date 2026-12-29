motif_se <- function(
  x,
  group = rep(c("A", "B"), each = ncol(x) / 2),
  subject = NULL,
  parent = "P",
  reference = colSums(x, na.rm = TRUE)
) {
  n <- nrow(x)
  labels <- c(paste0("child", seq_len(n - 1L)), "own")
  if (n == 1L) {
    labels <- "own"
  }
  dimnames(x) <- list(
    paste(parent, labels, sep = ":"),
    paste0("s", seq_len(ncol(x)))
  )
  info <- S4Vectors::DataFrame(group = group, row.names = colnames(x))
  if (!is.null(subject)) {
    info$subject <- subject
  }
  SummarizedExperiment::SummarizedExperiment(
    assays = list(
      abundance = x,
      reference = matrix(reference, n, ncol(x), byrow = TRUE)
    ),
    rowData = S4Vectors::DataFrame(
      parent_id = parent,
      parent = parent,
      part_id = labels,
      context = labels,
      own = labels == "own",
      n_parts = n
    ),
    colData = info,
    metadata = list(scale = "raw")
  )
}

motif_parents <- function(exp, ...) {
  get_tidy_result(gly_motif_redistribution(exp, ...), "parents")
}

test_that("fixed total switch agrees with a t test on the original balances", {
  child <- c(10, 15, 12, 18, 75, 80, 85, 79)
  x <- motif_se(rbind(child, 100 - child))
  fit <- gly_motif_redistribution(x)
  expect_s3_class(fit, "glystats_res")
  p <- get_tidy_result(fit, "parents")
  cxt <- get_tidy_result(fit, "contexts")
  raw <- get_raw_result(fit, "P")
  y <- log2((100 - child) / child)
  expected <- stats::t.test(y[1:4], y[5:8], var.equal = TRUE)
  expect_equal(p$method, "hotelling")
  expect_equal(p$statistic, unname(expected$statistic)^2)
  expect_equal(p$p_val, expected$p.value)
  expect_lt(p$p_adj, 0.001)
  expect_equal(as.numeric(raw$balances), y)
  expect_equal(raw$samples$log2_marginal, rep(0, 8))
  expect_equal(p$own_share, mean(1 - child / 100))
  expect_equal(cxt$shift_pp, c(1, -1) * (mean(child[5:8]) - mean(child[1:4])))
  expect_equal(cxt$.variable, rownames(x))
  expect_equal(
    p$residual_p_val,
    stats::t.test(log2(100 - child[1:4]), log2(100 - child[5:8]))$p.value
  )
  ref <- stats::setNames(seq(1, 8), colnames(x))
  fit2 <- gly_motif_redistribution(x[, 8:1], reference = ref)
  expect_equal(fit2$tidy_result$parents$p_val, p$p_val)
  expect_equal(
    fit2$raw_result$P$samples$log2_residual,
    rev(log2((100 - child) / seq(1, 8)))
  )
  expect_error(gly_motif_redistribution(x, reference = unname(ref)), "named")
})

test_that("measured zeros are scale invariant and missing samples remain excluded", {
  m <- rbind(
    c(0, 15, 12, 18, 75, 80, 85, 0),
    c(10, 20, 10, 10, 0, 10, 10, 10),
    c(10, 15, 5, 0, 5, 15, 12, 12)
  )
  scaled <- sweep(m, 2, 10^(-4:3), "*")
  a <- gly_motif_redistribution(motif_se(m))
  b <- gly_motif_redistribution(motif_se(scaled)[3:1, 8:1])
  expect_equal(a$tidy_result$parents, b$tidy_result$parents)
  expect_equal(a$tidy_result$contexts, b$tidy_result$contexts)
  expect_equal(a$tidy_result$parents$n_replaced, 4L)
  expect_equal(a$raw_result$P$shares[1, 1], 0)
  expect_true(all(is.finite(a$raw_result$P$balances)))
  expect_equal(a$raw_result$P$balances[1, 1], 1, ignore_attr = TRUE)
  m[, 1] <- 0
  m[2, 6] <- NA_real_
  fit <- gly_motif_redistribution(motif_se(m))
  p <- fit$tidy_result$parents
  expect_equal(p$n_missing, 1L)
  expect_equal(p$n_zero_parent, 1L)
  expect_equal(p$n_used, 6L)
  expect_equal(which(!fit$raw_result$P$samples$used), c(1, 6))
  expect_equal(p$residual_n_used, 6L)
  expect_true(fit$raw_result$P$samples$residual_used[6])
})

test_that("unavailable tests and a measured zero own part are identified", {
  a <- 1:8
  constant <- motif_se(rbind(a, 2 * a))
  expect_equal(motif_parents(constant)$failure_reason, "no_variation")
  expect_equal(motif_parents(motif_se(rbind(a)))$failure_reason, "single_part")
  empty <- motif_parents(motif_se(matrix(0, 2, 8)))
  expect_equal(empty$n_used, 0L)
  expect_true(is.na(empty$own_share))
  expect_equal(empty$failure_reason, "no_usable_samples")
  expect_true(is.na(empty$p_val))
  z <- motif_parents(motif_se(rbind(a, 9 - a, 0)))
  expect_equal(z$residual_failure_reason, "zero_residual")
  expect_true(is.na(z$residual_p_adj))
  expect_equal(z$own_share, 0)
  expect_equal(z$status, "ok")
  incomplete <- motif_parents(motif_se(rbind(a, 9 - a, c(NA, rep(0, 7)))))
  expect_equal(
    incomplete$residual_failure_reason,
    "insufficient_positive_residual"
  )
  equal <- motif_parents(motif_se(rbind(rep(1:4, 2), rep(4:1, 2))))
  expect_equal(equal$residual_p_val, 1)
  expect_equal(equal$residual_status, "ok")
  expect_error(motif_parents(constant[1, ]), "complete")
  S4Vectors::metadata(constant)$scale <- "log2"
  expect_error(motif_parents(constant), "linear")
})

test_that("paired tests align subjects, remove broken pairs and enumerate only flips", {
  a <- c(1, 3, 2, 4, 7, 8, 9, 6)
  subjects <- rep(1:4, 2)
  x <- motif_se(rbind(a, 10 - a), subject = subjects)
  x <- x[, c(6, 4, 2, 5, 7, 1, 3, 8)]
  p <- motif_parents(x, subject_col = "subject")
  y <- log2(a / (10 - a))
  expect_equal(p$method, "hotelling")
  expect_equal(p$p_val, stats::t.test(y[1:4], y[5:8], paired = TRUE)$p.value)
  expect_equal(
    p$residual_p_val,
    stats::t.test(log2(10 - a[1:4]), log2(10 - a[5:8]), paired = TRUE)$p.value
  )
  SummarizedExperiment::assay(x)["P:child1", "s2"] <- NA_real_
  fit <- gly_motif_redistribution(x, subject_col = "subject")
  expect_equal(fit$tidy_result$parents$n_used, 6L)
  expect_setequal(
    colnames(fit$raw_result$P$shares),
    paste0("s", c(1, 3, 4, 5, 7, 8))
  )
  bad <- x
  SummarizedExperiment::colData(bad)$subject <- 1
  expect_error(motif_parents(bad, subject_col = "subject"), "at most one")
  # Four parts in three pairs. All differences are equal and nonzero.
  m <- cbind(matrix(1, 4, 3), matrix(c(1, 2, 3, 4), 4, 3))
  se <- motif_se(m, subject = rep(1:3, 2))
  exact <- gly_motif_redistribution(se[, 6:1], subject_col = "subject")
  p <- exact$tidy_result$parents
  expect_equal(p$method, "paired_sign_flip")
  expect_equal(p$fallback, "high_dimension")
  expect_equal(p$p_val, 2 / 8)
  expect_true(exact$raw_result$P$redistribution$exact)
})

test_that("PERMANOVA agrees with exact allocation and hand-computed Aitchison SS", {
  m <- cbind(matrix(1, 4, 3), matrix(c(1, 2, 3, 4), 4, 3))
  p <- motif_parents(motif_se(m))
  expect_equal(p$method, "permanova")
  expect_equal(p$p_val, 2 / choose(6, 3))
  singular <- motif_parents(motif_se(rbind(1:8, 1:8, 8:1)))
  expect_equal(singular$method, "permanova")
  expect_equal(singular$fallback, "singular_covariance")
  g <- rep(letters[1:3], each = 3)
  part <- c(1, 2, 3, 4, 5, 6, 7, 8, 9)
  x <- motif_se(rbind(part, 10 - part), g, subject = rep(1:3, 3))
  expect_error(motif_parents(x, subject_col = "subject"), "exactly two groups")
  withr::local_seed(132)
  saved <- .Random.seed
  result <- motif_parents(x, permutations = 199L, seed = 23)
  expect_identical(.Random.seed, saved)
  expect_equal(result, motif_parents(x[, 9:1], permutations = 199L, seed = 23))
  y <- log2(part / (10 - part))
  expected <- stats::oneway.test(y ~ g, var.equal = TRUE)
  expect_equal(result$statistic, unname(expected$statistic))
  expect_equal(result$max_shift_pp, 60)
  expect_equal(
    result$residual_p_val,
    stats::oneway.test(log2(10 - part) ~ g, var.equal = TRUE)$p.value
  )
  expect_true(result$p_val >= 1 / 200 && result$p_val <= 1)
})

test_that("adjustment separates testable residuals and redistribution across sites", {
  a <- 1:8
  first <- motif_se(rbind(a, 9 - a), parent = "site1")
  second <- motif_se(rbind(c(1:4, 3, 5, 6, 4), 9 - a, 0), parent = "site2")
  third <- motif_se(rbind(rev(a), a + 2), parent = "site3")
  se <- rbind(first, second, third)
  SummarizedExperiment::rowData(se)$protein <- "P"
  SummarizedExperiment::rowData(se)$protein_site <- rep(1:3, c(2, 3, 2))
  SummarizedExperiment::rowData(se)$parent <- "shared"
  p <- motif_parents(se)
  expect_equal(p$protein_site, 1:3)
  expect_equal(p$p_adj, stats::p.adjust(p$p_val, "BH"))
  expect_equal(
    p$residual_p_adj[c(1, 3)],
    stats::p.adjust(p$residual_p_val[c(1, 3)], "BH")
  )
  expect_true(is.na(p$residual_p_adj[2]))
  expect_false("p_adj" %in% names(motif_parents(se, p_adj_method = NULL)))
})

test_that("random labels give calibrated two-group tests on null log-ratios", {
  withr::local_seed(403)
  # Use a loose upper bound to detect severe inflation, not to assert size.
  p <- replicate(200, {
    logs <- matrix(stats::rnorm(72), 3)
    labels <- factor(sample(rep(1:2, each = 12)))
    .test_redistribution(logs, labels, FALSE, 99L)$p_val
  })
  expect_true(all(is.finite(p)))
  expect_lt(mean(p < 0.05), 0.12)
})

test_that("site-specific leaves do not contribute to residual testing", {
  one <- motif_se(rbind(rep(0, 8), 1:8))
  SummarizedExperiment::rowData(one)$n_carriers <- c(0L, 1L)
  fit <- gly_motif_redistribution(one)
  expect_equal(fit$tidy_result$parents$residual_n_used, 0L)
  expect_equal(fit$tidy_result$parents$residual_failure_reason, "no_children")
  expect_false(any(fit$raw_result$P$samples$residual_used))
  SummarizedExperiment::assay(one)[1, 2] <- 1
  expect_error(gly_motif_redistribution(one), "without structural carriers")
})
