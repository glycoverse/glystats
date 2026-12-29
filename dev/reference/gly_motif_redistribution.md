# Test changes in the allocation of motif occurrences

Compare the composition of mutually exclusive child contexts and the
residual (own) part of each parent. Test positive residual abundance
separately in a common log-ratio frame.

## Usage

``` r
gly_motif_redistribution(
  exp,
  group_col = "group",
  subject_col = NULL,
  reference = NULL,
  zero_fraction = 0.5,
  permutations = 999L,
  seed = 1L,
  p_adj_method = "BH"
)
```

## Arguments

- exp:

  The unlogged `SummarizedExperiment` returned by
  `glydet::decompose_motifs()`, or an equivalent object. The assay
  `abundance` has parts in rows and samples in columns.
  [`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  requires character `parent_id` (unique across sites), `parent`,
  `part_id`, `context`, logical `own`, and numeric `n_parts`. Retain all
  parts of each selected parent, including its own row.

- group_col:

  Name of the group column in
  [`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html).
  The first factor level is the reference. Character values are
  converted to a factor.

- subject_col:

  Optional subject column for paired two-group data. Each subject can
  contribute at most one sample per group. Multi-group tests require
  independent samples.

- reference:

  Optional positive linear reference per sample, named by sample ID, in
  the units of the abundance assay. Missing entries exclude samples from
  residual tests. By default the `reference` assay supplies the glycome
  or site total (one for relative abundances). Use the same denominator
  as for marginal log-ratios.

- zero_fraction:

  Fraction of the smallest positive part in a sample used to replace
  measured zeros for redistribution only, between 0 and 1.

- permutations:

  Monte Carlo permutations, default 999. Small two-group designs are
  enumerated when the number of allocations is at most
  `permutations + 1`.

- seed:

  Integer random seed used locally for Monte Carlo tests.

- p_adj_method:

  Adjustment method for
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html), applied
  separately to each test family. Use `NULL` to skip adjustment.

## Value

A `glystats_res` object. Use
[`get_tidy_result()`](https://glycoverse.github.io/glystats/dev/reference/get_tidy_result.md)
to access `"parents"` (sample counts, mean `own_share`, maximum absolute
shift in percentage points, redistribution method, statistic, `p_val`,
`p_adj`, status and failure reason, plus separate `residual_*` results)
or `"contexts"` (part IDs, named group mean proportions, `shift_pp` and
own indicator). Shifts and residual log-ratio estimates are second minus
first for two groups and maximum minus minimum for more groups. Failed
tests have missing p-values. Without adjustment the adjusted columns are
omitted. `raw_result` is indexed by parent ID and includes sample
selection, original shares, log-ratios and test details.

## Details

A sample needs all parts observed and a positive parent total. Only
complete pairs contribute in paired designs. Parts zero throughout the
eligible samples are omitted from log-ratios. Within each sample zeros
are replaced proportionally to the smallest positive part, preserving
scale invariance. Reported shares use the original values. Check
sensitivity to `zero_fraction` when zeros are frequent.

Two-group tests use Hotelling's squared T on base-2 additive log-ratios
against the first active part in radix order. The covariance must have
full rank and the balance dimension must be smaller than both group
sizes. Otherwise independent groups use one-way PERMANOVA on Aitchison
distances, and pairs use sign flips of subject differences in centered
log-ratios (squared norm of the mean difference). Multi-group tests
always use one-way PERMANOVA. Monte Carlo p-values include the observed
allocation. Exchangeability is required. Dispersion differences can
affect PERMANOVA, particularly for unbalanced groups.

Residual tests use log2(own / reference) for positive observations only,
with a Welch or paired t-test or ordinary one-way ANOVA. Their usable
samples can differ from those for redistribution. `zero_residual` means
all own values are observed zeros with a parent present. It has no
residual p-value. Missing values, untestable variation and a
non-significant test are distinct outcomes. Leaves have no child
contexts and are excluded from residual testing. Adjustment is separate
across testable parents (including sites) for each of the two tests.

## References

Zhao and Bojar, Carbohydrate Research, 110179.
[doi:10.1016/j.carres.2026.110179](https://doi.org/10.1016/j.carres.2026.110179)
.

## Examples

``` r
parts <- rbind(sialyl = c(1, 2, 3, 7, 8, 9), own = c(9, 8, 7, 3, 2, 1))
colnames(parts) <- paste0("s", 1:6)
x <- SummarizedExperiment::SummarizedExperiment(
  assays = list(abundance = parts, reference = parts * 0 + 10),
  rowData = S4Vectors::DataFrame(
    parent_id = "LacNAc", parent = "LacNAc", part_id = rownames(parts),
    context = rownames(parts), own = c(FALSE, TRUE), n_parts = 2L
  ),
  colData = S4Vectors::DataFrame(group = rep(c("A", "B"), each = 3))
)
fit <- gly_motif_redistribution(x)
get_tidy_result(fit, "parents")
#> # A tibble: 1 × 25
#>   parent_id parent n_parts n_active n_used n_missing n_zero_parent n_replaced
#>   <chr>     <chr>    <int>    <int>  <int>     <int>         <int>      <int>
#> 1 LacNAc    LacNAc       2        2      6         0             0          0
#> # ℹ 17 more variables: own_share <dbl>, max_shift_pp <dbl>, method <chr>,
#> #   statistic <dbl>, p_val <dbl>, status <chr>, failure_reason <chr>,
#> #   fallback <chr>, residual_n_used <int>, residual_estimate <dbl>,
#> #   residual_method <chr>, residual_statistic <dbl>, residual_p_val <dbl>,
#> #   residual_status <chr>, residual_failure_reason <chr>, p_adj <dbl>,
#> #   residual_p_adj <dbl>
get_tidy_result(fit, "contexts")
#> # A tibble: 2 × 8
#>   parent_id parent .variable part_id context own   mean_shares shift_pp
#>   <chr>     <chr>  <chr>     <chr>   <chr>   <lgl> <list>         <dbl>
#> 1 LacNAc    LacNAc own       own     own     TRUE  <dbl [2]>        -60
#> 2 LacNAc    LacNAc sialyl    sialyl  sialyl  FALSE <dbl [2]>         60
```
