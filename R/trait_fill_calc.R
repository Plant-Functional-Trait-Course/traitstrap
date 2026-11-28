trait_fill_calc <- function(comm, traits,
                            scale_hierarchy, global,
                            taxon_col, trait_col,
                            value_col, abundance_col,
                            treatment_col, treatment_level,
                            other_col, keep_all, min_n_in_sample, 
                            extra_taxonomic_levels,
                            use_treat, leaf_id) {
  
  # prepare extra_taxonomic levels
  if(length(extra_taxonomic_levels) > 0) {
    extra_taxonomic_levels <- paste0(extra_taxonomic_levels, "_comm")
  }
  
  # calculate plot scale sum of abundances
  comm <- comm |>
    group_by(across(all_of(c(as.character(scale_hierarchy), other_col)))) |>
    # calculate sum abundance
    mutate(sum_abun = sum(.data[[abundance_col]]))
  
  # make ordered factor of scale hierarchy
  scale_hierarchy <- factor(scale_hierarchy,
                            levels = rev(scale_hierarchy),
                            ordered = TRUE
  )
  
  #### iterate over grouping hierarchy####
  out <- scale_hierarchy |>
    map(~ {
      scale_level <- .x
      
      # drop scales from the hierarchy
      scale_drop <- as.character(
        scale_hierarchy[scale_hierarchy < scale_level]
      )
      
      # scales to keep
      scale_keep <- as.character(
        scale_hierarchy[scale_hierarchy >= scale_level]
      )
      
      traits <- traits |> select(-any_of(scale_drop))
      result <- comm |>
        ungroup() |> # avoids dplyr problem #5473
        # join to traits
        inner_join(traits,
                   by = c(scale_keep, taxon_col),
                   suffix = c("_comm", "_trait"),
                   relationship = "many-to-many"
        ) |>
        # group by kept scales
        group_by(
          across(all_of(c(
            scale_keep, other_col,
            trait_col, taxon_col, "sum_abun"
          )))
        )
      # filter if using treatment_col
      if (use_treat) {
        if (treatment_level == scale_level) {
          col_comm <- paste0(treatment_col, "_comm")
          col_trait <- paste0(treatment_col, "_trait")
          result <- result |>
            filter( # same treatment OR first level (must be control)
              .data[[col_comm]] == .data[[col_trait]] |
                .data[[col_trait]] == levels(.data[[col_trait]])[1]
            )
        }
      }
      # calculate weights
      result <- result |>
        ungroup() |>
        group_by(across(all_of(unique(c(
          as.character(scale_hierarchy),
          taxon_col, trait_col, other_col, 
          extra_taxonomic_levels
        ))))) |>
        mutate(
          n_sample = n(),
          weight = .data[[abundance_col]] / .data$n_sample,
          level = scale_level
        )
      
      result
    }) |>
    list_rbind() # end of iterate over grouping hierarchy
  
  # check some output
  if (nrow(out) == 0) {
    stop("No output.
       Check taxon names and plot/site names in the community and
       trait data frames match.")
  }
  
  # get max number available
  out <- out |>
    ungroup() |>
    group_by(across(all_of(c(
      as.character(scale_hierarchy),
      taxon_col, trait_col, other_col, 
      extra_taxonomic_levels
    )))) |>
    mutate(max_n_in_sample = max(.data$n_sample))
  
  #### filter out lowest good level of hierarchy for each taxon & trait ####
  if (!keep_all) { # keep only finest scale trait data available
    out <- out |>
      ungroup() |>
      group_by(across(all_of(c(
        as.character(scale_hierarchy),
        taxon_col, trait_col, other_col
      )))) |>
      filter(
        # group has more than minimum number in sample
        .data$n_sample >= min_n_in_sample |
          # OR maximum number when max is lower than required
          (.data$n_sample == .data$max_n_in_sample &
             .data$max_n_in_sample <= min_n_in_sample)
      ) |>
      # filter lowest level available by group
      filter(.data$level == min(.data$level))
  }
  
  out <- out |>
    ungroup() |> # avoids dplyr problem #5473
    group_by(across(all_of(c(
      as.character(scale_hierarchy),
      trait_col, other_col
    ))))
  
  # add treatment group if used
  if (!is.null(treatment_col)) {
    out <- out |>
      group_by(.data[[paste0(treatment_col, "_comm")]], .add = TRUE)
  }
  
  # set arguments as attributes so next functions have access to them
  attrib <- tibble::lst(
    scale_hierarchy, taxon_col, trait_col,
    value_col, abundance_col, other_col,
    treatment_col, treatment_level, leaf_id
  )
  attr(out, "attrib") <- attrib
  
  class(out) <- c("filled_trait", class(out))
  
  out
}