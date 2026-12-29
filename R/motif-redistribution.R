#' Test changes in the allocation of motif occurrences
#'
#' Compare the composition of mutually exclusive child contexts and the
#' residual (own) part of each parent. Test positive residual abundance
#' separately in a common log-ratio frame.
#'
#' @param exp The unlogged `SummarizedExperiment` returned by
#'   `glydet::decompose_motifs()`, or an equivalent object. The assay
#'   `abundance` has parts in rows and samples in columns. `rowData()`
#'   requires character `parent_id` (unique across sites), `parent`,
#'   `part_id`, `context`, logical `own`, and numeric `n_parts`.
#'   Retain all parts of each selected parent, including its own row.
#' @param group_col Name of the group column in `colData()`. The first
#'   factor level is the reference. Character values are converted to a factor.
#' @param subject_col Optional subject column for paired two-group data.
#'   Each subject can contribute at most one sample per group. Multi-group
#'   tests require independent samples.
#' @param reference Optional positive linear reference per sample, named
#'   by sample ID, in the units of the abundance assay. Missing entries
#'   exclude samples from residual tests. By default the `reference` assay
#'   supplies the glycome or site total (one for relative abundances).
#'   Use the same denominator as for marginal log-ratios.
#' @param zero_fraction Fraction of the smallest positive part in a sample
#'   used to replace measured zeros for redistribution only, between 0 and 1.
#' @param permutations Monte Carlo permutations, default 999. Small two-group
#'   designs are enumerated when the number of allocations is at most
#'   `permutations + 1`.
#' @param seed Integer random seed used locally for Monte Carlo tests.
#' @param p_adj_method Adjustment method for [stats::p.adjust()], applied
#'   separately to each test family. Use `NULL` to skip adjustment.
#'
#' @details
#' A sample needs all parts observed and a positive parent total. Only
#' complete pairs contribute in paired designs. Parts zero throughout the
#' eligible samples are omitted from log-ratios. Within each sample zeros
#' are replaced proportionally to the smallest positive part, preserving
#' scale invariance. Reported shares use the original values. Check sensitivity
#' to `zero_fraction` when zeros are frequent.
#'
#' Two-group tests use Hotelling's squared T on base-2 additive log-ratios
#' against the first active part in radix order. The covariance must have
#' full rank and the balance dimension must be smaller than both group
#' sizes. Otherwise independent groups use one-way PERMANOVA on Aitchison
#' distances, and pairs use sign flips of subject differences in centered
#' log-ratios (squared norm of the mean difference). Multi-group tests
#' always use one-way PERMANOVA. Monte Carlo p-values include the observed
#' allocation. Exchangeability is required. Dispersion differences can affect
#' PERMANOVA, particularly for unbalanced groups.
#'
#' Residual tests use log2(own / reference) for positive observations only,
#' with a Welch or paired t-test or ordinary one-way ANOVA. Their usable
#' samples can differ from those for redistribution. `zero_residual` means
#' all own values are observed zeros with a parent present. It has no
#' residual p-value. Missing values, untestable variation and a
#' non-significant test are distinct outcomes. Leaves have no child contexts
#' and are excluded from residual testing. Adjustment is separate across
#' testable parents (including sites) for each of the two tests.
#'
#' @returns A `glystats_res` object. Use [get_tidy_result()] to access
#'   `"parents"` (sample counts, mean `own_share`, maximum absolute shift
#'   in percentage points, redistribution method, statistic, `p_val`, `p_adj`,
#'   status and failure reason, plus separate `residual_*` results) or
#'   `"contexts"` (part IDs, named group mean proportions, `shift_pp` and
#'   own indicator). Shifts and residual log-ratio estimates are second
#'   minus first for two groups and maximum minus minimum for more groups.
#'   Failed tests have missing p-values. Without adjustment the adjusted
#'   columns are omitted. `raw_result` is indexed by parent ID and includes
#'   sample selection, original shares, log-ratios and test details.
#'
#' @references Zhao and Bojar, Carbohydrate Research, 110179.
#'   \doi{10.1016/j.carres.2026.110179}.
#' @examples
#' parts <- rbind(sialyl = c(1, 2, 3, 7, 8, 9), own = c(9, 8, 7, 3, 2, 1))
#' colnames(parts) <- paste0("s", 1:6)
#' x <- SummarizedExperiment::SummarizedExperiment(
#'   assays = list(abundance = parts, reference = parts * 0 + 10),
#'   rowData = S4Vectors::DataFrame(
#'     parent_id = "LacNAc", parent = "LacNAc", part_id = rownames(parts),
#'     context = rownames(parts), own = c(FALSE, TRUE), n_parts = 2L
#'   ),
#'   colData = S4Vectors::DataFrame(group = rep(c("A", "B"), each = 3))
#' )
#' fit <- gly_motif_redistribution(x)
#' get_tidy_result(fit, "parents")
#' get_tidy_result(fit, "contexts")
#' @export
gly_motif_redistribution <- function(
  exp,
  group_col = "group",
  subject_col = NULL,
  reference = NULL,
  zero_fraction = 0.5,
  permutations = 999L,
  seed = 1L,
  p_adj_method = "BH"
) {
  .assert_data_container(exp)
  checkmate::assert_string(group_col)
  checkmate::assert_string(subject_col, null.ok = TRUE)
  checkmate::assert_choice(
    p_adj_method,
    stats::p.adjust.methods,
    null.ok = TRUE
  )
  checkmate::assert_int(permutations, lower = 1L)
  checkmate::assert_int(seed, lower = 0L)
  checkmate::assert_number(zero_fraction, lower = 0, upper = 1)
  if (zero_fraction == 0 || zero_fraction == 1) {
    cli::cli_abort("Use a zero fraction strictly between 0 and 1.")
  }
  data <- .motif_input(exp, reference)
  info <- .get_sample_info(exp)
  groups <- .extract_and_validate_groups(
    info,
    group_col,
    min_count = 2L,
    show_info = FALSE
  )$groups
  if (anyNA(groups)) {
    cli::cli_abort("Group labels cannot be missing.")
  }
  subjects <- .set_test_subjects(info, subject_col, group_col)
  design <- NULL
  if (!is.null(subjects)) {
    if (nlevels(groups) != 2L) {
      cli::cli_abort("Pairing requires exactly two groups.")
    }
    design <- .set_test_design(groups, subjects)
  }
  names(groups) <- colnames(data$x)
  ids <- sort(unique(data$rows$parent_id), method = "radix")
  indices <- split(
    seq_len(nrow(data$x)),
    factor(data$rows$parent_id, levels = ids)
  )
  fits <- withr::with_seed(
    seed,
    lapply(indices, function(i) {
      i <- i[order(data$rows$part_id[i], method = "radix")]
      .motif_parent(
        data$x[i, , drop = FALSE],
        data$rows[i, ],
        data$reference[i, , drop = FALSE],
        groups,
        design,
        zero_fraction,
        permutations
      )
    })
  )
  parents <- dplyr::bind_rows(lapply(fits, `[[`, "parent"))
  if (!is.null(p_adj_method)) {
    parents$p_adj <- stats::p.adjust(parents$p_val, method = p_adj_method)
    parents$residual_p_adj <- stats::p.adjust(
      parents$residual_p_val,
      method = p_adj_method
    )
  }
  out <- structure(
    list(
      tidy_result = list(
        parents = parents,
        contexts = dplyr::bind_rows(lapply(fits, `[[`, "contexts"))
      ),
      raw_result = lapply(fits, `[[`, "raw"),
      meta_data = .get_meta_data(exp),
      preprocessing = list(
        input_scale = "raw",
        analysis_scale = "log2 ratios",
        log_transform = FALSE,
        group_col = group_col,
        subject_col = subject_col,
        groups = levels(groups),
        zero_fraction = zero_fraction,
        reference = reference %||% "reference assay",
        permutations = permutations,
        seed = seed,
        p_adj_method = p_adj_method
      )
    ),
    class = c("glystats_motif_redistribution_res", "glystats_res")
  )
  .record_se_identity(out, exp)
}

.motif_input <- function(exp, reference) {
  transformation <- .resolve_transformation(
    exp,
    FALSE,
    default = FALSE,
    method = "log2"
  )
  if (transformation$input_scale != "raw") {
    cli::cli_abort("Motif parts require linear abundances.")
  }
  if (
    !nrow(exp) ||
      !ncol(exp) ||
      !"abundance" %in% SummarizedExperiment::assayNames(exp)
  ) {
    cli::cli_abort(
      "Supply a non-empty motif decomposition with an abundance assay."
    )
  }
  x <- as.matrix(SummarizedExperiment::assay(exp, "abundance"))
  dimnames(x) <- list(
    .se_axis_ids(exp, "variable"),
    .se_axis_ids(exp, "sample")
  )
  if (!is.numeric(x) || any(is.infinite(x)) || any(x < 0, na.rm = TRUE)) {
    cli::cli_abort("Parts must be finite, non-negative or missing.")
  }
  rows <- tibble::as_tibble(as.list(SummarizedExperiment::rowData(exp)))
  ids <- c("parent_id", "parent", "part_id", "context")
  required <- c(ids, "own", "n_parts")
  if (
    !all(required %in% names(rows)) ||
      anyNA(rows[required]) ||
      !all(vapply(
        rows[ids],
        function(x) is.character(x) && all(nzchar(x)),
        logical(1)
      )) ||
      !is.logical(rows$own) ||
      !is.numeric(rows$n_parts)
  ) {
    cli::cli_abort(
      "Invalid motif part annotations. Supply {.field {required}} in rowData."
    )
  }
  if ("n_carriers" %in% names(rows)) {
    checkmate::assert_integerish(
      rows$n_carriers,
      lower = 0L,
      any.missing = FALSE
    )
    if (any(x[rows$n_carriers == 0L, , drop = FALSE] > 0, na.rm = TRUE)) {
      cli::cli_abort(
        "A part without structural carriers cannot have positive abundance."
      )
    }
  }
  rows$.variable <- rownames(x)
  if (is.null(reference)) {
    if (!"reference" %in% SummarizedExperiment::assayNames(exp)) {
      cli::cli_abort(
        "Provide a reference assay or a named {.arg reference} vector."
      )
    }
    ref <- as.matrix(SummarizedExperiment::assay(exp, "reference"))
    if (
      !is.numeric(ref) || any(is.infinite(ref)) || any(ref < 0, na.rm = TRUE)
    ) {
      cli::cli_abort("Invalid reference assay.")
    }
  } else {
    checkmate::assert_numeric(reference, len = ncol(x), finite = TRUE)
    if (
      any(reference <= 0, na.rm = TRUE) ||
        anyDuplicated(names(reference)) ||
        !setequal(names(reference), colnames(x)) ||
        .se_axis_map(exp, "sample")$generated
    ) {
      cli::cli_abort(
        "Use positive reference values named by unique sample IDs."
      )
    }
    ref <- matrix(reference[colnames(x)], nrow(x), ncol(x), byrow = TRUE)
  }
  dimnames(ref) <- dimnames(x)
  list(x = x, rows = rows, reference = ref)
}

.motif_indices <- function(usable, groups, design) {
  if (is.null(design)) {
    idx <- which(usable)
    return(idx[order(groups[idx], names(groups)[idx], method = "radix")])
  }
  ok <- usable[design$ref_indices] & usable[design$test_indices]
  idx <- which(ok)
  idx <- idx[order(design$subjects[idx], method = "radix")]
  c(design$ref_indices[idx], design$test_indices[idx])
}

.positive_log_ratio <- function(x, reference) {
  ok <- !is.na(x) & x > 0 & !is.na(reference) & reference > 0
  result <- rep(NA_real_, length(x))
  result[ok] <- log2(x[ok]) - log2(reference[ok])
  stats::setNames(result, names(x))
}

.motif_parent <- function(
  x,
  rows,
  ref,
  groups,
  design,
  zero_fraction,
  permutations
) {
  identity <- intersect(
    c("parent_id", "parent", "protein", "protein_site"),
    names(rows)
  )
  if (
    any(rows$n_parts != nrow(rows)) ||
      sum(rows$own) != 1L ||
      anyDuplicated(rows$part_id) ||
      nrow(unique(rows[identity])) != 1L
  ) {
    cli::cli_abort(
      "Keep each parent's complete, unique partition with one own row and a single site."
    )
  }
  own <- x[rows$own, ]
  reference <- ref[rows$own, ]
  if (!identical(as.vector(ref), rep(unname(reference), each = nrow(x)))) {
    cli::cli_abort(
      "All parts within a parent must use the same sample reference."
    )
  }
  paired <- !is.null(design)
  total <- colSums(x)
  usable <- !is.na(total) & total > 0
  i <- .motif_indices(usable, groups, design)
  observed <- x[, i, drop = FALSE]
  shares <- sweep(observed, 2, total[i], "/")
  active <- rowSums(observed > 0) > 0
  logs <- .motif_log_parts(observed[active, , drop = FALSE], zero_fraction)
  balances <- .motif_balances(logs)
  fit <- .test_redistribution(logs, groups[i], paired, permutations, balances)

  by_group <- vapply(
    levels(groups),
    function(g) {
      idx <- which(groups[i] == g)
      if (!length(idx)) {
        return(rep(NA_real_, nrow(x)))
      }
      rowMeans(shares[, idx, drop = FALSE])
    },
    numeric(nrow(x))
  )
  dim(by_group) <- c(nrow(x), nlevels(groups))
  colnames(by_group) <- levels(groups)
  shift <- if (nlevels(groups) == 2L) {
    by_group[, 2] - by_group[, 1]
  } else {
    apply(by_group, 1, function(v) diff(range(v)))
  }
  contexts <- rows[c(identity, ".variable", "part_id", "context", "own")]
  contexts$mean_shares <- lapply(seq_len(nrow(x)), function(j) by_group[j, ])
  contexts$shift_pp <- 100 * as.numeric(shift)

  log_own <- .positive_log_ratio(own, reference)
  leaf <- nrow(x) == 1L ||
    ("n_carriers" %in% names(rows) && all(rows$n_carriers[!rows$own] == 0L))
  j <- if (leaf) {
    integer()
  } else {
    .motif_indices(is.finite(log_own), groups, design)
  }
  residual <- if (leaf) {
    .motif_failed("no_children")
  } else if (!anyNA(own) && all(own == 0) && any(usable)) {
    .motif_failed("zero_residual")
  } else {
    .test_residual(log_own[j], groups[j], paired)
  }

  parent <- dplyr::bind_cols(
    rows[1, identity],
    tibble::tibble(
      n_parts = nrow(x),
      n_active = sum(active),
      n_used = length(i),
      n_missing = sum(is.na(total)),
      n_zero_parent = sum(total == 0, na.rm = TRUE),
      n_replaced = sum(observed[active, , drop = FALSE] == 0),
      own_share = if (length(i)) mean(shares[rows$own, ]) else NA_real_,
      max_shift_pp = max(abs(contexts$shift_pp)),
      method = fit$method,
      statistic = fit$statistic,
      p_val = fit$p_val,
      status = fit$status,
      failure_reason = fit$failure_reason,
      fallback = fit$fallback %||% NA_character_,
      residual_n_used = length(j),
      residual_estimate = residual$estimate %||% NA_real_,
      residual_method = residual$method,
      residual_statistic = residual$statistic,
      residual_p_val = residual$p_val,
      residual_status = residual$status,
      residual_failure_reason = residual$failure_reason
    )
  )
  samples <- tibble::tibble(
    .sample = colnames(x),
    group = unname(groups),
    parent_abundance = unname(total),
    used = seq_len(ncol(x)) %in% i,
    residual_used = seq_len(ncol(x)) %in% j,
    log2_marginal = unname(.positive_log_ratio(total, reference)),
    log2_residual = unname(log_own)
  )
  raw <- list(
    samples = samples,
    shares = shares,
    balances = balances,
    denominator = if (nrow(logs)) rownames(logs)[1] else NA_character_,
    redistribution = fit,
    residual = residual
  )
  list(parent = parent, contexts = contexts, raw = raw)
}
