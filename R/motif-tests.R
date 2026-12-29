# Ratios use positive parts only to choose the replacement. Closing again
# would add one constant to every log in a sample, which cancels in ALR/CLR.
.motif_log_parts <- function(x, zero_fraction) {
  logs <- log2(x)
  for (i in which(colSums(x == 0) > 0L)) {
    zero <- x[, i] == 0
    logs[zero, i] <- min(logs[!zero, i]) + log2(zero_fraction)
  }
  logs
}

.motif_failed <- function(reason) {
  list(
    method = NA_character_,
    statistic = NA_real_,
    p_val = NA_real_,
    status = "failed",
    failure_reason = reason
  )
}

.motif_fit <- function(method, statistic, p_val, ...) {
  list(
    method = method,
    statistic = unname(statistic),
    p_val = unname(p_val),
    status = "ok",
    failure_reason = NA_character_,
    ...
  )
}

.motif_balances <- function(logs) {
  if (nrow(logs) < 2L) {
    return(logs[integer(), , drop = FALSE])
  }
  sweep(logs[-1, , drop = FALSE], 2, logs[1, ], "-")
}

.test_redistribution <- function(
  logs,
  groups,
  paired,
  permutations,
  balances = .motif_balances(logs)
) {
  if (!ncol(logs)) {
    return(.motif_failed("no_usable_samples"))
  }
  if (any(table(groups) < 2L)) {
    return(.motif_failed("insufficient_samples"))
  }
  if (nrow(logs) < 2L) {
    return(.motif_failed("single_part"))
  }
  if (max(abs(balances - balances[, 1])) < 1e-10) {
    return(.motif_failed("no_variation"))
  }
  clr <- t(sweep(logs, 2, colMeans(logs), "-"))
  if (nlevels(groups) > 2L) {
    return(.motif_permanova(clr, groups, permutations))
  }

  # The selected paired samples are ordered by subject within each group.
  first <- groups == levels(groups)[1]
  ref <- t(balances[, first, drop = FALSE])
  test <- t(balances[, !first, drop = FALSE])
  if (paired && max(abs(test - ref)) < 1e-10) {
    return(.motif_failed("no_within_pair_change"))
  }
  reason <- "high_dimension"
  if (ncol(ref) < min(nrow(ref), nrow(test))) {
    # These are already log-ratios. Use the numerical core of gly_set_test
    # directly, without its expression-scale transformation or set discovery.
    t2 <- if (paired) {
      .hotelling_one_sample(test - ref)
    } else {
      .hotelling_two_sample(ref, test)
    }
    if (
      t2$status == "ok" &&
        t2$df1 == ncol(ref) &&
        all(diag(t2$covariance) > 1e-20) &&
        is.finite(t2$p_val)
    ) {
      return(.motif_fit(
        "hotelling",
        t2$statistic,
        t2$p_val,
        df1 = t2$df1,
        df2 = t2$df2
      ))
    }
    reason <- "singular_covariance"
  }

  fit <- if (paired) {
    delta <- clr[!first, , drop = FALSE] - clr[first, , drop = FALSE]
    .motif_sign_flips(delta, permutations)
  } else {
    .motif_permanova(clr, groups, permutations)
  }
  fit$fallback <- reason
  fit
}

# Include the observed allocation once for Monte Carlo p-values. Exact
# enumeration already contains it. Treat floating-point ties as ties.
.motif_tail <- function(null, observed, exact) {
  exceed <- sum(null >= observed - abs(observed) * 1e-12)
  (exceed + !exact) / (length(null) + !exact)
}

.motif_sign_flips <- function(delta, permutations) {
  n <- nrow(delta)
  exact <- 2^n <= permutations + 1
  if (exact) {
    codes <- seq_len(2^n) - 1L
    signs <- vapply(
      seq_len(n),
      function(j) {
        1 - 2 * ((codes %/% 2^(j - 1)) %% 2)
      },
      numeric(length(codes))
    )
  } else {
    signs <- matrix(
      sample(c(-1, 1), permutations * n, replace = TRUE),
      ncol = n
    )
  }
  statistic <- sum(colMeans(delta)^2)
  null <- rowSums((signs %*% delta / n)^2)
  .motif_fit(
    "paired_sign_flip",
    statistic,
    .motif_tail(null, statistic, exact),
    permutations = length(null),
    exact = exact
  )
}

.motif_permanova <- function(clr, groups, permutations) {
  # Euclidean distances between CLR rows are Aitchison distances.
  # With fixed group sizes pseudo-F increases monotonically in between SS.
  # Comparing SS avoids 0/0 and Inf/Inf for perfectly separated groups.
  x <- sweep(clr, 2, colMeans(clr), "-")
  labels <- as.integer(groups)
  n <- nrow(x)
  k <- nlevels(groups)
  sizes <- tabulate(labels, k)
  between <- function(z) sum(rowsum(x, z, reorder = TRUE)^2 / sizes)
  observed <- between(labels)
  total <- sum(x^2)
  within <- total - observed
  statistic <- if (within <= total * 1e-14) {
    Inf
  } else {
    (observed / (k - 1)) / (within / (n - k))
  }
  exact <- k == 2L && choose(n, sizes[1]) <= permutations + 1
  if (exact) {
    null <- utils::combn(n, sizes[1], FUN = function(idx) {
      z <- rep.int(2L, n)
      z[idx] <- 1L
      between(z)
    })
  } else {
    null <- replicate(permutations, between(sample(labels)))
  }
  .motif_fit(
    "permanova",
    statistic,
    .motif_tail(null, observed, exact),
    permutations = length(null),
    exact = exact
  )
}

.test_residual <- function(log_own, groups, paired) {
  if (any(table(groups) < 2L)) {
    return(.motif_failed("insufficient_positive_residual"))
  }
  means <- tapply(log_own, groups, mean)
  estimate <- if (length(means) == 2L) {
    diff(as.numeric(means))
  } else {
    diff(range(means))
  }
  if (paired) {
    first <- groups == levels(groups)[1]
    variation <- stats::sd(log_own[!first] - log_own[first])
  } else {
    variation <- max(tapply(log_own, groups, stats::sd))
  }
  if (variation < 1e-10) {
    fit <- .motif_failed("no_residual_variance")
  } else if (nlevels(groups) == 2L) {
    first <- groups == levels(groups)[1]
    fit <- stats::t.test(log_own[!first], log_own[first], paired = paired)
    fit <- .motif_fit(
      if (paired) "paired_t" else "welch_t",
      fit$statistic,
      fit$p.value
    )
  } else {
    fit <- stats::oneway.test(log_own ~ groups, var.equal = TRUE)
    fit <- .motif_fit("anova", fit$statistic, fit$p.value)
  }
  fit$estimate <- estimate
  fit
}
