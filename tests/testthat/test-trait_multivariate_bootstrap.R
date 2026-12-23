context("trait_multivariate_bootstrap")

test_that("trait_multivariate_bootstrap differentiates too few and too many traits", {
  data(community)
  data(trait)

  comm_sub <- community |>
    dplyr::filter(PlotID %in% c("A", "B"), Site == "1")

  # Valid complete_only = TRUE run succeeds
  filled_complete <- trait_fill(
    comm = comm_sub,
    traits = trait,
    scale_hierarchy = c("Site", "PlotID"),
    taxon_col = "Taxon",
    value_col = "Value",
    trait_col = "Trait",
    abundance_col = "Cover",
    complete_only = TRUE,
    leaf_id = "ID"
  )

  boot_ok <- trait_multivariate_bootstrap(
    filled_complete,
    fun = cor,
    nrep = 2,
    sample_size = 20
  )
  expect_s3_class(boot_ok, "tbl_df")

  # Incomplete set of traits (< n_traits)
  filled_incomplete <- trait_fill(
    comm = comm_sub,
    traits = trait,
    scale_hierarchy = c("Site", "PlotID"),
    taxon_col = "Taxon",
    value_col = "Value",
    trait_col = "Trait",
    abundance_col = "Cover",
    complete_only = FALSE
  )

  expect_error(
    trait_multivariate_bootstrap(
      filled_incomplete,
      fun = cor,
      nrep = 2,
      sample_size = 20
    ),
    regexp = "incomplete set of traits"
  )

  # Too many measurements per leaf (> n_traits)
  filled_keep_all <- trait_fill(
    comm = comm_sub,
    traits = trait,
    scale_hierarchy = c("Site", "PlotID"),
    taxon_col = "Taxon",
    value_col = "Value",
    trait_col = "Trait",
    abundance_col = "Cover",
    keep_all = TRUE,
    complete_only = TRUE,
    leaf_id = "ID"
  )

  expect_error(
    trait_multivariate_bootstrap(
      filled_keep_all,
      fun = cor,
      nrep = 2,
      sample_size = 20
    ),
    regexp = "more measurements than expected traits"
  )

  # Both incomplete and over-represented leaves
  first_id <- filled_complete$ID[1]
  filled_both <- dplyr::bind_rows(
    filled_complete,
    filled_complete |> dplyr::filter(ID == first_id) |> dplyr::slice(1),
    filled_incomplete |> dplyr::filter(!(ID %in% filled_complete$ID))
  )
  attr(filled_both, "attrib") <- attr(filled_complete, "attrib")

  expect_error(
    trait_multivariate_bootstrap(
      filled_both,
      fun = cor,
      nrep = 2,
      sample_size = 20
    ),
    regexp = "incomplete set of traits.*more measurements than expected traits"
  )
})
