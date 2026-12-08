#' Calculate carbonate production rates from benthic census data
#'
#' @author Hannah Barkley
#'
#' @param data Benthic field data set.
#' @param dbase_type Production database to use ("IPRB", "NCRMP", or "Custom").
#' @param macro_rates Rates for macroborers ("IPRB" or "NCRMP").
#' @param micro_rates Rates for microborers ("IPRB" or "NCRMP").
#' @param full_summary Return full list of summaries or only site-level summary.
#' @param prod_dbase_custom Custom production database dataframe.
#' @param qc_check Remove transects where rugosity < 1.
#'
#' @import dplyr
#' @import tools
#' @import tidyr
#' @import reshape2
#'
#' @export process_prod

process_prod <- function(data,
                         dbase_type = "NCRMP",
                         macro_rates = "IPRB",
                         micro_rates = "IPRB",
                         full_summary = TRUE,
                         prod_dbase_custom = NULL,
                         qc_check = FALSE,
                         ...) {
  
  # Restore user options on exit
  old_opts <- options(dplyr.summarise.inform = FALSE, scipen = 999)
  on.exit(options(old_opts), add = TRUE)
  
  first_non_na <- function(x) {
    valid <- x[!is.na(x)]
    if (length(valid) == 0) x[1] else valid[1]
  }
  
  # 1. Calculate production rates for each data row
  calc_prod_output <- tryCatch({
    run_calc_prod(data, dbase_type, prod_dbase_custom)
  }, error = function(e) {
    message("Critical failure in run_calc_prod: ", e$message)
    return(NULL)
  })
  
  if (is.null(calc_prod_output)) {
    stop("Process halted: run_calc_prod could not execute.")
  }
  
  if (nrow(calc_prod_output$error_log) > 0) {
    warning(paste(nrow(calc_prod_output$error_log), "rows failed. See error_log in output."))
  }
  
  data             <- calc_prod_output$data
  transect_summary <- calc_prod_output$transect_summary
  error_log        <- calc_prod_output$error_log
  
  # 2. Quality Control (Rugosity Check)
  if (isTRUE(qc_check)) {
    bad_idx <- which(!is.na(transect_summary$TRANSECT_RUGOSITY) & transect_summary$TRANSECT_RUGOSITY < 1)
    bad_transects <- transect_summary$OCC_SITEID_TRANSECT[bad_idx]
    
    if (length(bad_transects) > 0) {
      data             <- data[!data$OCC_SITEID_TRANSECT %in% bad_transects, ]
      transect_summary <- transect_summary[!transect_summary$OCC_SITEID_TRANSECT %in% bad_transects, ]
    }
  }
  
  # 3. Summarize at different levels
  run_sum <- function(s_by, lvl) {
    summarize_prod(
      data, 
      transect_summary, 
      dbase_type,
      prod_dbase_custom = prod_dbase_custom,
      summarize_by = s_by, 
      level = lvl, 
      macro_rates = macro_rates, 
      micro_rates = micro_rates
    )
  }
  
  # TRANSECT LEVEL
  prod_transect_substratecode  <- run_sum("substrate code", "transect")
  prod_transect_substrateclass <- run_sum("substrate class", "transect")
  prod_transect_coral          <- run_sum("coral group", "transect")
  prod_transect                <- run_sum("overall", "transect")
  
  # SITE LEVEL
  prod_site_substratecode  <- run_sum("substrate code", "site")
  prod_site_substrateclass <- run_sum("substrate class", "site")
  prod_site_coral          <- run_sum("coral group", "site")
  prod_site                <- run_sum("overall", "site")
  
  # 4. Generate Site-Level Metadata from complete transect_summary
  sites_metadata <- transect_summary %>%
    group_by(OCC_SITEID) %>%
    summarize(
      across(
        .cols = any_of(c("REGION", "REGIONCODE", "YEAR", "CRUISE_ID", 
                         "LOCALDATE", "LOCATION", "LOCATIONCODE", 
                         "LATITUDE", "LONGITUDE", "SITE_DEPTH_M", "SITEVISITID")), 
        .fns = ~ first_non_na(.x)
      ),
      .groups = "drop"
    )
  
  # 5. Helper Function: Repair Site Metadata & Prune Unobserved Groups
  clean_and_filter_coral_summary <- function(coral_df, meta_df) {
    if (is.null(coral_df) || nrow(coral_df) == 0) return(coral_df)
    
    meta_cols <- setdiff(names(meta_df), "OCC_SITEID")
    meta_cols <- intersect(meta_cols, names(coral_df))
    
    # Step A: Repair metadata for sites with 0 corals (Base R loop avoids cur_column scoping issues)
    repaired_df <- coral_df %>%
      left_join(meta_df, by = "OCC_SITEID", suffix = c("", ".meta"))
    
    for (col in meta_cols) {
      meta_col <- paste0(col, ".meta")
      if (meta_col %in% names(repaired_df)) {
        repaired_df[[col]] <- dplyr::coalesce(repaired_df[[col]], repaired_df[[meta_col]])
        repaired_df[[meta_col]] <- NULL
      }
    }
    
    # Step B: Identify existing metric columns
    cover_col <- intersect(c("SUBSTRATE_COVER_PCT_MEAN", "SUBSTRATE_COVER_PCT"), names(repaired_df))[1]
    prod_col  <- intersect(c("SUBSTRATE_CARB_PROD_KG_M2_YR_MEAN", "SUBSTRATE_CARB_PROD_KG_M2_YR"), names(repaired_df))[1]
    
    if (!"CORAL_GROUP" %in% names(repaired_df)) return(repaired_df)
    
    # Step C: Find groups that have non-zero cover OR non-zero production
    observed_groups <- repaired_df %>%
      group_by(CORAL_GROUP) %>%
      summarise(
        total_cover = if (!is.na(cover_col)) sum(.data[[cover_col]], na.rm = TRUE) else 0,
        total_prod  = if (!is.na(prod_col))  sum(.data[[prod_col]], na.rm = TRUE) else 0,
        .groups     = "drop"
      ) %>%
      filter(total_cover > 0 | total_prod > 0) %>%
      pull(CORAL_GROUP)
    
    # Step D: Filter out unobserved groups
    repaired_df %>% filter(CORAL_GROUP %in% observed_groups)
  }
  
  prod_site_coral     <- clean_and_filter_coral_summary(prod_site_coral, sites_metadata)
  prod_transect_coral <- clean_and_filter_coral_summary(prod_transect_coral, sites_metadata)
  
  # 6. Output Packaging
  if (isTRUE(full_summary)) {
    obs_cols <- c("REGION", "REGIONCODE", "YEAR", "CRUISE_ID", "LOCATION", "LOCATIONCODE", 
                  "OCC_SITEID", "SITEVISITID", "LATITUDE", "LONGITUDE", "SITE_DEPTH_M", 
                  "LOCALDATE", "CB_METHOD", "CB_TRANSECTID", "OCC_SITEID_TRANSECT", 
                  "TRANSECT_PLANAR_LENGTH_M", "SUBSTRATE_CLASS", "SUBSTRATE_NAME", 
                  "SUBSTRATE_CODE", "MORPHOLOGY", "MORPHOLOGYCODE", "SUBSTRATE_COVER_CM", 
                  "COLONY_PROD_G_YR", "COLONY_PROD_G_YR_L95", "COLONY_PROD_G_YR_U95")
    
    data <- data[, intersect(names(data), obs_cols)]
    
    return(list(
      summary_site                    = prod_site,
      summary_site_substrateclass     = prod_site_substrateclass,
      summary_site_coral              = prod_site_coral,
      summary_site_substratecode      = prod_site_substratecode,
      summary_transect                = prod_transect,
      summary_transect_substrateclass = prod_transect_substrateclass,
      summary_transect_coral          = prod_transect_coral,
      summary_transect_substratecode  = prod_transect_substratecode,
      data                            = data,
      transect_summary                = transect_summary,
      sites_metadata                  = sites_metadata,
      error_log                       = error_log
    ))
  } else {
    return(prod_site)
  }
}