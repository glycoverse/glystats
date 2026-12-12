# The test fixture contains 12 samples in four groups (C, H, M and Y).
# Run this script from the package root to refresh it from the pGlyco files.
set.seed(123)
test_gp_se <- glyread::read_pglyco3_pglycoquant(
  "data-raw/test_gp_res.list",
  glycan_type = "N"
) |>
  glyclean::auto_clean() |>
  glyexp::mutate_col(
    .sample = stringr::str_split_i(.sample, "-", -1),
    group = stringr::str_split_i(.sample, "_", 1)
  )

saveRDS(
  test_gp_se,
  "tests/testthat/fixtures/test_gp_se.rds",
  compress = "xz",
  version = 3
)
