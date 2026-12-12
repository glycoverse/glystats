# Changelog

## glystats (development version)

## glystats 0.16.0

### Breaking changes

- Statistical analyses and
  [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  no longer accept
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  objects. Pass a `SummarizedExperiment`, `GlycomicSE`, or
  `GlycoproteomicSE`. Use `.variable` and `.sample` for feature and
  sample IDs in new results. (#41)

### New features

- New
  [`gly_ebam()`](https://glycoverse.github.io/glystats/dev/reference/gly_ebam.md)
  compares two independent groups using signed EBAM scores, posterior
  probabilities of differential abundance, and permutation FDR for each
  posterior threshold. (#40)
- New
  [`gly_pattern_hunter()`](https://glycoverse.github.io/glystats/dev/reference/gly_pattern_hunter.md)
  finds variables that follow or oppose a named group template using
  sample-level Pearson, Spearman, or Kendall correlations and reports
  multiple-testing-adjusted p-values. (#37)
- New
  [`gly_sam()`](https://glycoverse.github.io/glystats/dev/reference/gly_sam.md)
  compares two independent groups using signed SAM scores, reports
  permutation FDR across thresholds, and retains excluded features with
  their reasons. (#39)
- New
  [`gly_som()`](https://glycoverse.github.io/glystats/dev/reference/gly_som.md)
  maps glycan or sample abundance profiles to a self-organizing grid and
  reports unit assignments, distances, and excluded profiles. (#38)

### Bug fixes

- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  now applies the default twofold cutoff to `GlycoproteomicSE`
  comparisons with available fold changes even when `exp_type` is
  absent. Set `fc_cutoff = NULL` for significance-only filtering. (#41)

## glystats 0.15.1

### Differential tests and model fitting

- Multigroup tests skip post-hoc testing for features with missing
  omnibus p-values. (#35)
- Paired tests count only subjects with observed group assignments and
  match subject and group identifiers even when they contain separator
  characters. (#36)
- Post-hoc tests and fold changes preserve group labels containing
  hyphens or separator text when matching groups and reporting the
  direction of a comparison. (#35)
- [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  tests the group effect after adjustment for every covariate and uses
  that result to select features for post-hoc comparisons. (#36)
- Repeated-measures
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  keeps sample weights and offsets aligned with subjects after
  reordering samples or excluding incomplete observations. (#35)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  preserve tidy statistics and post-hoc results when `qr = FALSE` omits
  the QR decomposition from returned models. (#35)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  report unadjusted pairwise p-values in `p_val` alongside the adjusted
  values in `p_adj`. Weighted one-way ANOVA uses the fitted group
  precisions for Tukey p-values and confidence intervals. (#36)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  retain features with an unestimable group effect or zero residual
  degrees of freedom and return `NA` for unavailable tests. (#36)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  use the original fitted model for parametric post-hoc comparisons,
  including when model weights are supplied. (#35)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  derives eta-squared and partial eta-squared from the model fitted for
  each feature, including its sample weights. (#35)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md),
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  accept comparisons such as `contrasts = "H_vs_C"` and report C
  relative to H in the tidy post-hoc results. Adjusted p-values still
  use the full family of comparisons, and character contrasts no longer
  trigger a model-matrix warning. (#35)
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md),
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  apply `subset` consistently to subject matching, omnibus tests, effect
  sizes, fold changes, and post-hoc tests. (#35)
- [`gly_cox()`](https://glycoverse.github.io/glystats/dev/reference/gly_cox.md)
  forwards sample weights, subsets, and fitting controls to
  [`survival::coxph()`](https://rdrr.io/pkg/survival/man/coxph.html) and
  reports unrecognized arguments before fitting individual features.
  (#35)
- [`gly_fold_change()`](https://glycoverse.github.io/glystats/dev/reference/gly_fold_change.md)
  and post hoc comparisons now use the available observations in each
  group to calculate fold changes. Comparisons involving a group with no
  observations for a feature return `NA`. (#33)
- [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  runs post-hoc comparisons on the groups observed for each feature when
  a group has only missing values. (#36)
- [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and
  [`gly_linear_model()`](https://glycoverse.github.io/glystats/dev/reference/gly_linear_model.md)
  preserve observation and sample weights when filtering all-missing
  features, including when the remaining assay is square. (#35)
- [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and
  [`gly_linear_model()`](https://glycoverse.github.io/glystats/dev/reference/gly_linear_model.md)
  report unsupported fit arguments and reject `ndups` values other than
  1 that would break the correspondence between results and input
  features. (#35)
- [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  distinguishes group levels whose names map to the same R identifier,
  including when a group name collides with a covariate column in the
  design. (#35)
- [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  rejects empty or missing contrast labels and comparisons of a group
  with itself. (#35)
- [`gly_set_test()`](https://glycoverse.github.io/glystats/dev/reference/gly_set_test.md)
  retains nonconstant profiles measured in small units and keeps missing
  stratum labels distinct from literal annotation values. (#36)
- [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md)
  and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md)
  honor `paired = TRUE` by pairing observations in within-group order
  when no subject column is supplied, and report a conflict for
  `paired = FALSE` with `subject_col`. (#35)
- [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md)
  and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md)
  report unrecognized test arguments before fitting individual features.
  (#35)

### Multivariate analysis and correlation

- [`gly_cor()`](https://glycoverse.github.io/glystats/dev/reference/gly_cor.md)
  accepts `type` as an alias for `method` and reports an error when they
  specify different correlations. (#35)
- [`gly_cor()`](https://glycoverse.github.io/glystats/dev/reference/gly_cor.md)
  retains correlations and observation counts between auxiliary
  variables supplied through `y` when every assay feature is missing.
  (#35)
- [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  keeps cluster sizes supplied through `members` aligned when
  all-missing rows are removed. (#35)
- [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  routes `method` to the distance or linkage calculation according to
  its value and accepts explicit `dist.method` and `hclust.method`
  arguments. (#35)
- [`gly_kmeans()`](https://glycoverse.github.io/glystats/dev/reference/gly_kmeans.md)
  and
  [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  assign zero distance to constant coordinates during scaling.
  [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  returns an empty tree and missing cluster assignments for a single
  sample. (#36)
- [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  passes its default `ortho_i = NA` to `ropls` for automatic selection
  of orthogonal components. Use `ortho_i = 0` for a PLS fit. (#35)
- Multivariate analyses including
  [`gly_pca()`](https://glycoverse.github.io/glystats/dev/reference/gly_pca.md),
  [`gly_tsne()`](https://glycoverse.github.io/glystats/dev/reference/gly_tsne.md),
  [`gly_umap()`](https://glycoverse.github.io/glystats/dev/reference/gly_umap.md),
  and
  [`gly_kmeans()`](https://glycoverse.github.io/glystats/dev/reference/gly_kmeans.md)
  report unrecognized backend arguments even on all-missing assays.
  (#35)
- [`gly_pca()`](https://glycoverse.github.io/glystats/dev/reference/gly_pca.md)
  accepts the backend scaling argument `scale.` and retains tidy sample
  scores when `retx = FALSE` omits scores from the raw fit. (#35)
- [`gly_pca()`](https://glycoverse.github.io/glystats/dev/reference/gly_pca.md)
  reports the retained components for `rank.` and `tol` and calculates
  their explained-variance fractions against the total variance. (#35)
- [`gly_plsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_plsda.md)
  and
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  honor the backend component arguments `predI` and `orthoI`, including
  when constructing results for all-missing assays. Requests for
  orthogonal components in
  [`gly_plsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_plsda.md)
  direct callers to
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md).
  (#35)
- [`gly_umap()`](https://glycoverse.github.io/glystats/dev/reference/gly_umap.md)
  returns tidy coordinates alongside the full raw result when options
  such as `ret_model = TRUE` request additional output. (#35)

### Inputs and result tables

- Analysis functions that do not support group contrasts report an error
  when given `contrasts`, including when all assay values are missing.
  (#35)
- Result tables preserve feature annotations that share names with model
  estimates or adjusted p-values.
  [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  reports when the requested adjusted p-values are unavailable. (#36)
- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  reports unused arguments, including misspelled cutoff names. (#35)
- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  uses the supplied p-value and fold-change cutoffs even when feature
  annotations have the same names as the cutoff arguments. (#35)
- SE analyses preserve metadata names containing spaces or punctuation.
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  keep covariates in sample order when numeric sample labels are
  reordered, and
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  accepts covariates named `sample`, `variable`, or `log_value`. (#36)
- Two-group tests report the selected reference group, and
  [`gly_roc()`](https://glycoverse.github.io/glystats/dev/reference/gly_roc.md)
  reports the selected positive class. (#35)
- [`gly_roc()`](https://glycoverse.github.io/glystats/dev/reference/gly_roc.md)
  returns an empty coordinate table with the usual columns when every
  fit fails.
  [`get_tidy_result()`](https://glycoverse.github.io/glystats/dev/reference/get_tidy_result.md)
  reports an error when asked to extract a column of a single tidy
  table. (#36)

## glystats 0.15.0

### Breaking changes

- SE tidy results use `.variable` and `.sample` identity columns,
  including for complete unique names, and dotted correlation endpoints.
  Update consumers to use these columns; `identifiers$columns` records
  their names. Legacy experiment inputs retain their previous output.
  (#32)
- SE analyses identify samples and variables from the object axes
  instead of ordinary `sample` and `variable` metadata columns. Ordinary
  annotations are preserved, with `_metadata` suffixes resolving name
  conflicts. (#32)

### New features

- SE analyses support missing, empty, and repeated axis labels using
  unique input-position IDs. Results expose the original-label and
  position mapping in `identifiers`; filtering ambiguous variables
  requires the same unmodified input. See
  [`?gly_identity`](https://glycoverse.github.io/glystats/dev/reference/gly_identity.md).
  (#32)

## glystats 0.14.0

### Breaking changes

- `log_transform = TRUE` no longer applies a second logarithm to
  experiments marked `log`, `log2`, `log10`, or `logx`; it warns and
  uses the supplied values unchanged. Use `NULL` (the default) or
  `FALSE` to analyze logged values without this warning. (#31)
- `filter_sig_vars(fc_cutoff = NULL)` now disables fold-change filtering
  for glycoproteomics instead of selecting a cutoff of 2. Omit the
  argument or set it to `2` to retain the previous filtering behavior
  when fold changes are available. (#31)

### New features

- Analysis functions gain `log_transform = NULL` to recognize `raw`,
  natural-log (`log`), `log2`, `log10`, and `logx` metadata and avoid
  repeated logging. `TRUE` transforms raw data but warns and leaves
  logged inputs unchanged, `FALSE` keeps the supplied values, and
  missing metadata preserves each method’s historical default. Results
  record input and analysis scales in `preprocessing` without modifying
  the experiment. (#24, \#31)
- Differential tests retain native effects for `logx` transformed
  coordinates and report `NA` `log2fc` because abundance fold changes
  are undefined on this scale. (#31)
- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  uses significance-only filtering for `logx` inputs, warning and
  ignoring non-`NULL` fold-change cutoffs. `fc_cutoff = NULL` disables
  fold-change filtering on every scale; omitting it retains the default
  cutoff of 2 for glycoproteomics comparisons with available fold
  changes. Raw-scale limma results use significance-only filtering and
  reject explicit fold-change cutoffs. (#24, \#31)
- [`gly_fold_change()`](https://glycoverse.github.io/glystats/dev/reference/gly_fold_change.md)
  and differential tests calculate fold changes from `log`, `log2`, and
  `log10` inputs using group mean differences converted to log2 units.
  [`gly_fold_change()`](https://glycoverse.github.io/glystats/dev/reference/gly_fold_change.md)
  rejects `logx` inputs because abundance fold changes are undefined on
  this scale. (#24, \#31)
- [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and
  [`gly_linear_model()`](https://glycoverse.github.io/glystats/dev/reference/gly_linear_model.md)
  preserve native model units, convert `log`, `log2`, and `log10`
  contrasts to `log2fc`, and report raw-scale contrasts as `estimate`
  with `NA` log2 fold changes. (#24)

### Minor improvements and fixes

- Differential tests preserve feature identifiers that match internal
  analysis columns or covariate names instead of dropping, overwriting,
  or renaming those features. Duplicate assay row names remain rejected
  instead of pooling separate features. (#25)
- [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  forwards distance-only and clustering-only arguments to the correct
  function and reports the number of clusters remaining after each merge
  without an off-by-one error. (#26)
- [`gly_tsne()`](https://glycoverse.github.io/glystats/dev/reference/gly_tsne.md)
  and
  [`gly_umap()`](https://glycoverse.github.io/glystats/dev/reference/gly_umap.md)
  tidy results respect the requested embedding dimensions.
  One-dimensional fits no longer index a nonexistent second coordinate,
  and t-SNE retains additional dimensions, including its
  all-missing-data result. (#27)

## glystats 0.13.0

- All expression-analysis functions gain a validated `log_transform`
  argument. Existing transformation defaults, log bases, and
  pseudocounts are preserved; Cox, ROC, and fold-change default to
  `FALSE`. Set construction and testing share the selected scale.
  Optional fold-change transformation reports differences of log2 means
  (geometric-mean fold changes). (#23)

## glystats 0.12.0

### New features

- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md),
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md),
  and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md)
  gain a `subject_col` argument for subject-matched paired analyses,
  including repeated-measures ANOVA, Friedman tests, paired post-hoc
  comparisons, and paired effect sizes. (#21)
- [`gly_linear_model()`](https://glycoverse.github.io/glystats/dev/reference/gly_linear_model.md)
  now fits formula-based, limma-moderated models with interactions,
  adjustment variables, and named custom contrasts. (#16)
- [`gly_set_test()`](https://glycoverse.github.io/glystats/dev/reference/gly_set_test.md)
  now constructs and tests correlated variable sets in one call, retains
  isolated variables as singleton sets, and tests structurally
  rank-deficient sets in their nonredundant subspace when the observed
  contrast is estimable and classical sample-size requirements are met,
  without distinguishing identical profiles; custom sets remain
  available through `sets`. (#20)

### Minor improvements and bug fixes

- Analysis functions now accept experiments containing all-`NA`
  variables without errors, returning `NA` feature-level statistics,
  loadings, or clusters and `NULL` raw models when no variables can be
  fitted. (#17)

## glystats 0.11.2

- Documentation and vignettes now recommend `GlycomicSE` and
  `GlycoproteomicSE` containers with `SummarizedExperiment` accessors
  for Stage II of glycoverse/glyexp#15. (#15)

## glystats 0.11.1

- Statistical analysis functions now recognize legacy
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  and current `SummarizedExperiment` containers consistently across
  supported `glyexp` versions.

## glystats 0.11.0

### Breaking changes

- All `gly_*_()` matrix and vector interfaces are removed. Use the
  corresponding `gly_*()` function with a
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  or `SummarizedExperiment` object instead. (#12)
- `gly_enrich_go()`, `gly_enrich_kegg()`, `gly_enrich_reactome()`,
  `gly_enrich_wikipathways()`, `gly_enrich_do()`, `gly_enrich_ncg()`,
  and `gly_enrich_dgn()` are removed. These functions were deprecated in
  0.10.0. Use the corresponding functions in the `glyfun` package
  instead. (#13)

### New features

- All `gly_*()` analysis functions and
  [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  now accept `SummarizedExperiment` objects in addition to
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  objects. (#14)

## glystats 0.10.1

### Minor improvements and bug fixes

- Use a smaller log2 pseudo-count across DEA and clustering functions to
  reduce bias for low-intensity values (#10).

## glystats 0.10.0

### Breaking changes

- `gly_wgcna()`, `gly_wgcna_()`, `gly_consensus_clustering()`, and
  `gly_consensus_clustering_()` are removed. These functions were
  deprecated in 0.7.0. Use the `WGCNA` and `ConsensusClusterPlus`
  packages directly.

### Deprecations

- All enrichment analysis functions are now deprecated and will be
  removed in a future version: `gly_enrich_go()`, `gly_enrich_kegg()`,
  `gly_enrich_reactome()`, `gly_enrich_wikipathways()`,
  `gly_enrich_do()`, `gly_enrich_ncg()`, and `gly_enrich_dgn()`. Use the
  corresponding functions in the `glyfun` package instead.

## glystats 0.9.0

### Breaking changes

- [`get_tidy_result()`](https://glycoverse.github.io/glystats/dev/reference/get_tidy_result.md)
  is now type-stable: it always returns a tibble (or errors), instead of
  sometimes returning a list when `which` is omitted. When `tidy_result`
  is a list, the `which` argument is now required (#9).

### New features

- Add effect size calculations to
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md),
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md),
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md).
  Effect sizes (Cohen’s d, rank-biserial correlation, eta-squared, and
  epsilon-squared) are now included in the tidy results (#8).

### Minor improvements and bug fixes

- Fix a bug that caused statistics to have incorrect signs for
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md)
  and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md).
- Fix a bug that caused the `estimate` sign to be inconsistent in
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  results.

## glystats 0.8.0

### New features

- Add `meta_data` to all glystats results. This allows storing
  additional information with the result object that can be accessed
  later (#7).

### Minor improvements and bug fixes

- Remove duplicate reference group message in
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md)
  output.
- Update vignette function list.

## glystats 0.7.0

### Breaking changes

- Refactored enrichment API (`gly_enrich_go()`, `gly_enrich_kegg()`,
  `gly_enrich_reactome()`). These functions now use explicit parameters
  instead of `...`. Users must update their code to use new parameters
  (e.g., `p_cutoff` instead of `pvalueCutoff`).
- `gly_wgcna()`, `gly_wgcna_()`, `gly_consensus_clustering()`, and
  `gly_consensus_clustering_()` are deprecated and will be removed in a
  future version. These functions are too interactive and complex for a
  pipeline-friendly package.

### New features

- Add `gly_enrich_wikipathways()` and `gly_enrich_wikipathways_()` for
  WikiPathways enrichment analysis.
- Add `gly_enrich_do()` and `gly_enrich_do_()` for Disease Ontology
  enrichment analysis.
- Add `gly_enrich_ncg()` and `gly_enrich_ncg_()` for Network of Cancer
  Genes enrichment analysis.
- Add `gly_enrich_dgn()` and `gly_enrich_dgn_()` for DisGeNET enrichment
  analysis.

## glystats 0.6.5

### Minor improvements and bug fixes

- Update dependency strategy to use the r-universe repo.

## glystats 0.6.4

### Minor improvements and bug fixes

- Fix the bug that
  [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md)
  leaves a plotting device unclosed.

## glystats 0.6.3

### Minor improvements and bug fixes

- Fix the bug that
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  fails for site-specific motif experiments.

## glystats 0.6.2

### Breaking changes

- The `subject_cols` argument in
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  has been renamed into `subject_col`.

## glystats 0.6.1

### Minor improvements and bug fixes

- Fix the bug that
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  fails to work with experiments with all-NA variables.

## glystats 0.6.0

### New features

- Add
  [`gly_ancova()`](https://glycoverse.github.io/glystats/dev/reference/gly_ancova.md)
  for Analysis of Covariance (ANCOVA).
- Add covariate support to
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and `gly_limma_()` through the `covariate_cols` and the `covariates`
  arguments.

### Minor improvements and bug fixes

- Use the “limma-trend” method in
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  by default. This is more appropriate for glycomics and glycoproteomics
  data.
- Add CI to AUC values in the result of
  [`gly_roc()`](https://glycoverse.github.io/glystats/dev/reference/gly_roc.md).
- Update documentations about arguments.

## glystats 0.5.8

### Breaking changes

- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  now has a default `fc_cutoff` of `2` for glycoproteomics data, and
  `NULL` for other types of data.

## glystats 0.5.7

### Minor improvements and bug fixes

- Fix the bug that
  [`gly_pca()`](https://glycoverse.github.io/glystats/dev/reference/gly_pca.md)
  fails to work with experiments with constant variables. Now the
  constant variables are removed before PCA, with a warning issued.

## glystats 0.5.6

### Minor improvements and bug fixes

- Fix the bug that fold change estimation in
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  is not correct for glycomics data.

## glystats 0.5.5

### Minor improvements and bug fixes

- The `universe` argument of `gly_enrich_go()`, `gly_enrich_kegg()`, and
  `gly_enrich_reactome()` accepts a
  [`glyexp::experiment()`](https://glycoverse.github.io/glyexp/reference/experiment.html)
  object now.
- Optimize message output of
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md).
- The columns from sample information or variable information are joined
  right after the `sample` or `variable` column in the results now, not
  appending to the end as previously.
- Update documentation of
  [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  to inform about using the same experiment used for DEA.

## glystats 0.5.4

### Minor improvements and bug fixes

- [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  now doesn’t require `comparison` to be provided for
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  results. If `comparison` is not provided, a variable will be kept if
  it is significant in any comparison.

## glystats 0.5.3

### Minor improvements and fixes

- glystats now depends on the CRAN version of glyrepr.

## glystats 0.5.2

### Minor improvements and bug fixes

- Fix the bug in many functions that some parameters cannot be passed by
  `...` to the underlying statistical functions.

## glystats 0.5.1

### Minor improvements and bug fixes

- Fix bugs introduced by the breaking changes in `glyexp` 0.10.0.

## glystats 0.5.0

This is a big update! We make some breaking changes to the API, mainly
DEA functions. Now you can ensure these properties for all DEA results:

- The levels in the front are the reference group. For example, for
  groups with levels c(“A”, “B”), “A” is the reference group. For groups
  with levels c(“A”, “B”, “C”), “A” is the reference group in A-B and
  A-C comparisons, and “B” is the reference group in B-C comparisons.
- For the concept of “comparison”, either in result columns or as
  arguments, it is expected to be in the format of “ref_vs_test”.

### Breaking changes

- The `post_hoc` column in `tidy_result$main_test` of results from
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  is now in the format of “ref_vs_test” instead of “ref-test”.
- The `group1` and `group2` columns in `tidy_result$post_hoc_test` of
  results from
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  are renamed into `ref_group` and `test_group` for more clarity.
- In the `tidy_result` of
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md),
  the `comparison` column is replaced by the `ref_group` and
  `test_group` columns.
- The results of all functions now have a `p_val` column for raw
  p-values, a `p_adj` column for adjusted p-values, and a `log2fc`
  column for log2 fold change, if applicable. This consistence in column
  naming reduces the cognitive load.

### New features

- Add
  [`get_tidy_result()`](https://glycoverse.github.io/glystats/dev/reference/get_tidy_result.md)
  and
  [`get_raw_result()`](https://glycoverse.github.io/glystats/dev/reference/get_tidy_result.md)
  to get the tidy result tibble and the raw result list from a glystats
  result object. These functions are useful to be used in pipes.
- Add
  [`filter_sig_vars()`](https://glycoverse.github.io/glystats/dev/reference/filter_sig_vars.md)
  to filter the experiment using the results from glystats DEA functions
  to keep only significant variables.
- [`gly_fold_change()`](https://glycoverse.github.io/glystats/dev/reference/gly_fold_change.md)
  now supports multiple groups.
- The post-hoc results from
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  now have a `log2fc` column for log2 fold change.

### Minor improvements and bug fixes

- Update group information message in many functions. Instead of “Group
  1” and “Group 2”, now we use “Ref Group” and “Test Group” for more
  clarity.
- There are `ref_group` and `test_group` columns in the `tidy_result`
  tibble of
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  even for 2 groups now.
- Fix the bug that
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  failed to work with experiments with 2 groups.
- Fix the bug that the direction of fold change is not consistent when
  with 2 groups and with multiple groups.
- Fix the bug that
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  have NAs in the `post_hoc_test` tibble.
- Add `glyrepr` to dependencies to fix the result printing bug.

## glystats 0.4.2

### Minor improvements and bug fixes

- Update dependencies to depend on release versions of glycoverse
  packages.

## glystats 0.4.1

### Minor improvements and bug fixes

- Fix the `could not find function "%||%"` bug in
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md).
- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md),
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md),
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md),
  [`gly_cox()`](https://glycoverse.github.io/glystats/dev/reference/gly_cox.md),
  [`gly_roc()`](https://glycoverse.github.io/glystats/dev/reference/gly_roc.md),
  and their `gly_xxx_()` counterparts are now more robust. Previously,
  if the model failed to be fitted for any variable, the functions
  stopped with an error. Now, they only issue a warning and continue,
  assigning NAs in the results for those failed variables.

## glystats 0.4.0

### Breaking changes

- [`gly_plsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_plsda.md)
  now uses the `ropls` package as its backend instead of `mixOmics`.
  This changes the class of the object returned in the `raw_result` list
  element, which may affect downstream code that uses the raw result
  directly.

### New features

- Added permutation testing to
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  via the new `perm_test` parameter to assess model significance.
- The result from
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  now includes a `pcorr` column containing p-values for the correlation
  coefficients of features with the predictive component.

### Minor improvements and bug fixes

- Removed the check for n/p in
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  and
  [`gly_plsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_plsda.md),
  increasing flexibility for smaller datasets.
- Improved the error message when a specified grouping column is not
  found in the sample information.
- Fixed a bug in
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  that could cause duplicated messages to be printed.
- Fixed a bug in
  [`gly_oplsda()`](https://glycoverse.github.io/glystats/dev/reference/gly_oplsda.md)
  where the column for the first orthogonal component score (`o1`) could
  be missing from the result.
- Suppressed messages from dependency packages and extra blank lines
  when running `gly_enrich_go()` for a cleaner console output.
- Removed redundant `glystats` S3 classes from the tibbles in the
  `tidy_result`, simplifying the output object structure.

## glystats 0.3.0

### Breaking changes

This version introduces new API for all functions. Briefly, the
`return_raw` parameter is removed, and all functions now return a list
with two elements: `tidy_result` and `raw_result`. The concrete types of
`tidy_result` and `raw_result` depend. `tidy_result` can be a tibble, or
a list of tibbles. `raw_result` can be a single object returned by the
underlying statistical functions, or a list of such objects. This update
makes `glystats` easier to use. And more importantly, it allows the
`glyvis` package to access the raw results directly.

### Minor improvements and bug fixes

- Update the documentation of all functions to include the detailed
  column descriptions for the tibbles in `tidy_result`.
- All `gly_xxx_()` functions now accept a character vector as the
  `groups` parameter.
- Fix an issue that `gly_consensus_clustering()` sends plots to the plot
  panel when `output_file` is NULL. This is an inconsistent behavior
  compared to other functions, and it has been fixed.
- Update the documentation of `gly_consensus_clustering()` to emphasize
  the importance of `output_file`.
- Add an introduction vignette.

## glystats 0.2.3

### Minor improvements and bug fixes

- Make the parameters of
  [`gly_umap()`](https://glycoverse.github.io/glystats/dev/reference/gly_umap.md)
  and `gly_umap_()` consistent.
- Fix a bug that some functions returned values with duplicated S3
  classes.
- Fix inconsistent behaviours between
  [`gly_tsne()`](https://glycoverse.github.io/glystats/dev/reference/gly_tsne.md)
  and `gly_tsne_()`.

## glystats 0.2.2

### Bug fixes

- Fix a bug in test.

## glystats 0.2.1

### Minor improvements

- Change S3 class of the results of
  [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md),
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md),
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md),
  [`gly_ttest()`](https://glycoverse.github.io/glystats/dev/reference/gly_ttest.md),
  and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md).

## glystats 0.2.0

### Breaking changes

- [`gly_anova()`](https://glycoverse.github.io/glystats/dev/reference/gly_anova.md)
  and
  [`gly_kruskal()`](https://glycoverse.github.io/glystats/dev/reference/gly_kruskal.md)
  now return lists of two tibbles, one for main test and the other for
  post-hoc test.
- Remove the `method`, `dist_method` parameters from
  [`gly_hclust()`](https://glycoverse.github.io/glystats/dev/reference/gly_hclust.md).
- Remove the `max_iter`, `theta` parameters from
  [`gly_tsne()`](https://glycoverse.github.io/glystats/dev/reference/gly_tsne.md).
- Remove the `n_epochs`, `learning_rate`, `metric` parameters from
  [`gly_umap()`](https://glycoverse.github.io/glystats/dev/reference/gly_umap.md).

### New features

- Add a new set of API functions: all `gly_xxx()` functions now have a
  lower API counterpart `gly_xxx_()` that works with matrices directly,
  providing more flexibility for users who don’t use the glyexp package.
- Add
  [`gly_limma()`](https://glycoverse.github.io/glystats/dev/reference/gly_limma.md)
  and `gly_limma_()` to perform differential analysis using the limma
  package.
- Add
  [`gly_kmeans()`](https://glycoverse.github.io/glystats/dev/reference/gly_kmeans.md)
  and `gly_kmeans_()` to perform K-means clustering.
- Add `gly_wgcna()` and `gly_wgcna_()` to perform WGCNA analysis.
- Add `gly_consensus_clustering()` and `gly_consensus_clustering_()` to
  perform consensus clustering.
- Add
  [`gly_cox()`](https://glycoverse.github.io/glystats/dev/reference/gly_cox.md)
  and `gly_cox_()` to fit Cox proportional hazards model for survival
  analysis.
- Add `ref_group` parameter to `gly_ttext()` and
  [`gly_wilcox()`](https://glycoverse.github.io/glystats/dev/reference/gly_wilcox.md).

### Minor improvements and bug fixes

- Fix the bugs in many functions that parameter validations were not
  performed.
- Reduce size of the test data.
- Remove dependency on the `parameters` package.
