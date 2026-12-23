context("trait_fill")

test_that("trait_fill works", {
  #### setup ####
  mini_trait <- tidyr::crossing(
    taxon = c("sp1", "sp2"),
    site = c("A", "B"),
    plot = 1:2,
    trait = "trait"
  ) |>
    mutate(value = 1:8)

  mini_comm <- tidyr::crossing(
    taxon =  c("sp1", "sp2"),
    site = c("A", "B"),
    plot = 1:2
  ) |>
    mutate(cover = 5)

  #### test set 1 ####
  # select site A plot 2 - should get value from A1
  mini_trait1 <- mini_trait |>
    filter(!(taxon == "sp1" & site == "A" & plot == 2))

  ti_1 <- trait_fill(
    comm = mini_comm,
    traits = mini_trait1,
    scale_hierarchy = c("site", "plot"),
    taxon_col = "taxon",
    trait_col = "trait",
    value_col = "value",
    abundance_col = "cover",
    min_n_in_sample = 1
  )

  # check expected value of trait selected (A1 sp1)
  cond <- with(ti_1, (taxon == "sp1" & site == "A" & plot == 2))
  expect_equal(
    ti_1[cond, "value"],
    mini_trait[
      (mini_trait$taxon == "sp1" &
        mini_trait$site == "A" &
        mini_trait$plot == 1),
      "value"
    ]
  )
  # check selection from correct level (site)
  expect_equal(
    as.vector(ti_1[cond, "level", drop = TRUE]),
    "site"
  )
  # check selection from correct level (site)
  expect_equal(
    ti_1[cond, "weight", drop = TRUE],
    mini_comm[(mini_trait$taxon == "sp1" &
      mini_trait$site == "A" &
      mini_trait$plot == 1), "cover", drop = TRUE]
  )

  #### test set 2 ####
  # select site A sp1 - should get value from site B
  mini_trait2 <- mini_trait |>
    filter(!(taxon == "sp1" & site == "A"))

  ti_2 <- trait_fill(
    comm = mini_comm,
    traits = mini_trait2,
    scale_hierarchy = c("site", "plot"),
    taxon_col = "taxon",
    trait_col = "trait",
    value_col = "value",
    abundance_col = "cover",
    min_n_in_sample = 1
  )

  # check 2 entries for each sp1 in each plot in A (leave from each plot in B)
  expect_equal(
    nrow(with(ti_2, ti_2[site == "A" & taxon == "sp1" & plot == 1, ])),
    2
  )

  # check expected value of trait selected (B1B2 sp1)
  cond <- with(ti_2, (taxon == "sp1" & site == "A"))
  expect_equal(
    ti_2[cond, "value"][1:2, ],
    mini_trait[(mini_trait$taxon == "sp1" & mini_trait$site == "B"), "value"]
  )
  # check selection from correct level (global)
  expect_equal(
    as.vector(ti_2[cond, "level", drop = TRUE])[1],
    "global"
  )
  # check selection from correct level (site)
  expect_equal(
    ti_2[cond, "weight", drop = TRUE][1],
    mini_comm[(mini_trait$taxon == "sp1" &
      mini_trait$site == "A" &
      mini_trait$plot == 1), "cover", drop = TRUE] / 2
  )
  
  # check warning on taxa without traits with abundance > x%
  comm <- tibble::tibble(plot = "P", taxon = c("A1","A2","A3","B1","C1"),
                 genus = c("A","A","A","B","C"), abund = c(10, 20, 30, 40, 50))
  traits <- tibble::tibble(plot = "P", taxon = c("A1","A1","A1","B1","B1"),
                   genus = c("A","A","A","B","B"), trait = "x", value = c(1, 2, 3, 10, 11))
  expect_warning(trait_fill(comm, traits, scale_hierarchy = "plot", global = FALSE,
                  taxon_col = c("taxon", "genus"), trait_col = "trait", value_col = "value",
                  abundance_col = "abund", min_n_in_sample = 1))

  # check taxon hierarchy gives correct results
  f <- trait_fill(comm, traits, scale_hierarchy = "plot", global = FALSE,
             taxon_col = c("taxon", "genus"), trait_col = "trait", value_col = "value",
             abundance_col = "abund", min_n_in_sample = 1)
  max_n_in_sample <- f |> 
    dplyr::filter(taxon_level == "genus") |> 
    dplyr::pull(max_n_in_sample)
  expect_all_equal(max_n_in_sample, 3L)  
    
})

test_that("trait_fill rejects duplicated taxon entries at lowest hierarchy level", {
  data(community)
  data(trait)

  comm_sub <- community |>
    dplyr::filter(PlotID %in% c("A", "B"), Site == "1")

  comm_dup <- comm_sub |>
    dplyr::mutate(aspect = "W") |>
    dplyr::bind_rows(comm_sub |> dplyr::mutate(aspect = "E"))

  expect_error(
    trait_fill(
      comm = comm_dup,
      traits = trait,
      scale_hierarchy = c("Site", "PlotID"),
      taxon_col = "Taxon",
      value_col = "Value",
      trait_col = "Trait",
      abundance_col = "Cover",
      complete_only = TRUE,
      leaf_id = "ID"
    ),
    regexp = "Duplicated taxon entries"
  )

  # Including the extra grouping column in other_col resolves the duplication
  filled_other <- trait_fill(
    comm = comm_dup,
    traits = trait,
    scale_hierarchy = c("Site", "PlotID"),
    other_col = "aspect",
    taxon_col = "Taxon",
    value_col = "Value",
    trait_col = "Trait",
    abundance_col = "Cover",
    complete_only = TRUE,
    leaf_id = "ID"
  )
  expect_s3_class(filled_other, "filled_trait")

  # Grouped community data with duplicate taxon in same plot still errors
  expect_error(
    trait_fill(
      comm = comm_dup |> dplyr::group_by(Site),
      traits = trait,
      scale_hierarchy = c("Site", "PlotID"),
      taxon_col = "Taxon",
      value_col = "Value",
      trait_col = "Trait",
      abundance_col = "Cover"
    ),
    regexp = "Duplicated taxon entries"
  )
})
