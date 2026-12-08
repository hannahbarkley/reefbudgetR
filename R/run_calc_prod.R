#' Run calc_prod function across benthic observation rows
#'
#' @author Hannah Barkley
#'
#' @param data Benthic dataset to process.
#' @param dbase_type Production database type ("IPRB", "NCRMP", or "Custom").
#' @param prod_dbase_custom Optional custom database dataframe.
#'
#' @import dplyr
#' @import stringr
#' @export run_calc_prod

run_calc_prod <- function(data, dbase_type, prod_dbase_custom = NULL, ...) {
  if (dbase_type == "IPRB") {
    data$SUBSTRATE_CODE <- data$SUBSTRATE_CODE_IPRB
    prod_dbase <- prod_dbase_iprb
  }
  
  if (dbase_type == "NCRMP") {
    prod_dbase <- prod_dbase_ncrmp
  }
  
  if (dbase_type == "Custom") {
    prod_dbase <- prod_dbase_custom
    
    # Standard 19 NCRMP Coral Group Master Definitions
    ncrmp_group_defs <- data.frame(
      CORAL_GROUP      = c("ACBR", "ACTA", "ASMA", "BR", "ENC", "FOL", "FREE", "GOMA", "MASS", "MOBR", "MOEN", "MOFO", "PAEN", "PAMA", "POBR", "POCS", "POEN", "POLC", "POMA"),
      CORAL_GROUP_NAME = c("Branching Acropora", "Table Acropora", "Massive Astreopora", "Other branching corals", "Other encrusting corals", "Foliose corals", "Free-living corals", "Massive Goniastrea", "Other massive corals", "Other branching Montipora", "Encrusting Montipora", "Foliose Montipora", "Encrusting Pavona", "Massive Pavona", "Branching Porites", "Branching Pocillopora", "Encrusting Porites", "Laminar columnar Porites", "Massive Porites"),
      SUBSTRATE_NAME   = c("Acropora sp", "Acropora cytherea", "Astreopora sp", "Other branching coral", "Other encrusting coral", "Other foliose coral", "Free-living coral", "Goniastrea sp", "Other massive coral", "Montipora sp (branching)", "Montipora sp", "Montipora sp (foliose)", "Pavona sp", "Pavona sp", "Porites compressa", "Pocillopora sp", "Porites sp", "Porites rus", "Porites sp"),
      SUBSTRATE_CODE   = c("ACSP", "ACYT", "ASMA", "BR", "ENC", "FOL", "FREE", "GOMA", "MASS", "MOBR", "MOEN", "MOFO", "PAEN", "PAMA", "POBR", "POCS", "POEN", "POLC", "POMA"),
      MORPHOLOGY       = c("Branching - Slow Growth", "Table", "Massive", "Branching", "Encrusting Mounding", "Foliose", "Free-living", "Massive", "Massive", "Branching", "Encrusting Mounding", "Foliose", "Encrusting Mounding", "Massive", "Branching - Fast Growth", "Branching - Slow Growth", "Encrusting Mounding", "Laminar columnar", "Massive"),
      MORPHOLOGYCODE   = c("BRSL", "TB", "MD", "BR", "EM", "FO", "FREE", "MD", "MD", "BR", "EM", "FO", "EM", "MD", "BRFA", "BRSL", "EM", "LC", "MD"),
      TAXA_LEVEL       = c("GENUS", "SPECIES", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "GENUS", "SPECIES", "GENUS", "GENUS", "SPECIES", "GENUS"),
      SUBSTRATE_CLASS  = "CORAL",
      EXTENSION_CM_YR  = 0.0,
      EXTENSION_CM_YR_CI = 0.0,
      DENSITY_G_CM3    = 1.0,
      DENSITY_G_CM3_CI = 0.0,
      CONVERSION_FACTOR = 0.0,
      stringsAsFactors = FALSE
    )
    
    # Extract unique location codes from database and benthic observations
    locs <- unique(stats::na.omit(c(prod_dbase$LOCATIONCODE, data$LOCATIONCODE)))
    if (length(locs) == 0) locs <- "DEFAULT"
    
    existing_groups <- unique(prod_dbase$CORAL_GROUP[prod_dbase$SUBSTRATE_CLASS == "CORAL"])
    missing_groups  <- setdiff(ncrmp_group_defs$CORAL_GROUP, existing_groups)
    
    # Auto-inject missing NCRMP groups into prod_dbase for all locations
    if (length(missing_groups) > 0) {
      missing_defs <- ncrmp_group_defs[ncrmp_group_defs$CORAL_GROUP %in% missing_groups, ]
      
      new_db_rows <- do.call(rbind, lapply(locs, function(loc) {
        df_loc <- missing_defs
        df_loc$LOCATIONCODE <- loc
        df_loc$LATITUDE     <- if ("LATITUDE" %in% names(prod_dbase)) {
          lat_val <- prod_dbase$LATITUDE[prod_dbase$LOCATIONCODE == loc]
          if (length(lat_val) > 0) lat_val[1] else NA_real_
        } else NA_real_
        return(df_loc)
      }))
      
      prod_dbase <- bind_rows(prod_dbase, new_db_rows)
    }
  }
  
  # Create transect-level summary
  transect_summary <- data %>%
    group_by(
      CRUISE_ID,
      REGION,
      REGIONCODE,
      LOCATION,
      LOCATIONCODE,
      OCC_SITEID,
      LOCALDATE,
      YEAR,
      SITEVISITID,
      LATITUDE,
      LONGITUDE,
      SITE_DEPTH_M,
      CB_METHOD,
      CB_TRANSECTID
    ) %>%
    summarize(
      TRANSECT_PLANAR_LENGTH_M = mean(as.numeric(TRANSECT_PLANAR_LENGTH_M), na.rm = TRUE),
      TRANSECT_TOTAL_SUBSTRATE_COVER_M = sum(SUBSTRATE_COVER_CM / 100, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      TRANSECT_RUGOSITY = TRANSECT_TOTAL_SUBSTRATE_COVER_M / TRANSECT_PLANAR_LENGTH_M,
      OCC_SITEID_TRANSECT = str_c(OCC_SITEID, CB_TRANSECTID, sep = "-")
    )
  
  # Add missing metadata to benthic observations using prod_dbase
  data <- data %>%
    left_join(
      prod_dbase %>%
        select(
          SUBSTRATE_CODE,
          SUBSTRATE_NAME,
          SUBSTRATE_CLASS,
          TAXA_LEVEL,
          CORAL_GROUP,
          CORAL_GROUP_NAME
        ) %>%
        distinct(SUBSTRATE_CODE, .keep_all = TRUE),
      by = "SUBSTRATE_CODE",
      suffix = c("", ".db")
    ) %>%
    mutate(
      SUBSTRATE_NAME   = if ("SUBSTRATE_NAME.db" %in% names(.))
        coalesce(SUBSTRATE_NAME, SUBSTRATE_NAME.db)
      else
        SUBSTRATE_NAME,
      SUBSTRATE_CLASS  = if ("SUBSTRATE_CLASS.db" %in% names(.))
        coalesce(SUBSTRATE_CLASS, SUBSTRATE_CLASS.db)
      else
        SUBSTRATE_CLASS,
      TAXA_LEVEL       = if ("TAXA_LEVEL.db" %in% names(.))
        coalesce(TAXA_LEVEL, TAXA_LEVEL.db)
      else
        TAXA_LEVEL,
      CORAL_GROUP      = if ("CORAL_GROUP.db" %in% names(.))
        coalesce(CORAL_GROUP, CORAL_GROUP.db)
      else
        CORAL_GROUP,
      CORAL_GROUP_NAME = if ("CORAL_GROUP_NAME.db" %in% names(.))
        coalesce(CORAL_GROUP_NAME, CORAL_GROUP_NAME.db)
      else
        CORAL_GROUP_NAME
    ) %>%
    mutate(across(c(TAXA_LEVEL, CORAL_GROUP, CORAL_GROUP_NAME), 
                  ~ ifelse(.x == "" | is.na(.x), NA_character_, .x))) %>%
    select(-ends_with(".db")) %>%
    mutate(
      MORPHOLOGYCODE = case_when(
        SUBSTRATE_CODE %in% c("PRUS", "PMRC") ~ "LC",
        TAXA_LEVEL == "SPECIES" ~ prod_dbase$MORPHOLOGYCODE[match(SUBSTRATE_CODE, prod_dbase$SUBSTRATE_CODE)],
        !is.na(MORPHOLOGYCODE) ~ MORPHOLOGYCODE,
        TRUE ~ NA_character_
      )
    )
  
  # Initialize error log
  error_log <- data.frame(
    row_index = integer(),
    transect_id = character(),
    substrate_code = character(),
    error_message = character(),
    stringsAsFactors = FALSE
  )
  
  # Log missing morphology entries for GENUS corals
  genus_errors <- data %>%
    filter(is.na(MORPHOLOGYCODE),
           TAXA_LEVEL == "GENUS",
           SUBSTRATE_CLASS == "CORAL")
  
  if (nrow(genus_errors) > 0) {
    warning(paste("\n⚠️ Skipping", nrow(genus_errors), "GENUS entries missing MORPHOLOGYCODE. Logged to error_log.\n"))
    
    morph_errors <- genus_errors %>%
      transmute(
        row_index = NA_integer_,
        transect_id = paste(OCC_SITEID, CB_TRANSECTID, sep = "-"),
        substrate_code = SUBSTRATE_CODE,
        error_message = "Critical Error - GENUS entry missing MORPHOLOGYCODE"
      )
    
    error_log <- bind_rows(error_log, morph_errors)
    data <- data %>% filter(!(is.na(MORPHOLOGYCODE) & TAXA_LEVEL == "GENUS" & SUBSTRATE_CLASS == "CORAL"))
  }
  
  # Match resolved MORPHOLOGYCODE to get CORAL_GROUP and MORPHOLOGY
  data <- data %>%
    left_join(
      prod_dbase %>%
        select(
          SUBSTRATE_CODE,
          MORPHOLOGYCODE,
          CORAL_GROUP,
          CORAL_GROUP_NAME,
          MORPHOLOGY
        ) %>%
        distinct(),
      by = c("SUBSTRATE_CODE", "MORPHOLOGYCODE"),
      suffix = c("", ".db")
    ) %>%
    mutate(
      CORAL_GROUP = if_else(
        SUBSTRATE_CODE %in% c("PRUS", "PMRC"),
        "POLC",
        if ("CORAL_GROUP.db" %in% names(.))
          coalesce(CORAL_GROUP, CORAL_GROUP.db)
        else
          CORAL_GROUP
      ),
      CORAL_GROUP_NAME = if_else(
        SUBSTRATE_CODE %in% c("PRUS", "PMRC"),
        "Laminar columnar Porites",
        if ("CORAL_GROUP_NAME.db" %in% names(.))
          coalesce(CORAL_GROUP_NAME, CORAL_GROUP_NAME.db)
        else
          CORAL_GROUP_NAME
      ),
      MORPHOLOGY = if_else(
        SUBSTRATE_CODE %in% c("PRUS", "PMRC"),
        "Laminar columnar",
        if ("MORPHOLOGY.db" %in% names(.))
          coalesce(MORPHOLOGY, MORPHOLOGY.db)
        else
          MORPHOLOGY
      )
    ) %>%
    select(-ends_with(".db"))
  
  data$COLONY_PROD_G_YR     <- NA_real_
  data$COLONY_PROD_G_YR_L95 <- NA_real_
  data$COLONY_PROD_G_YR_U95 <- NA_real_
  
  for (i in seq_len(nrow(data))) {
    
    loc_code <- if (dbase_type == "Custom") data$LOCATIONCODE[i] else NULL
    
    calc_i <- tryCatch({
      calc_prod(
        substrate_class    = data$SUBSTRATE_CLASS[i],
        substrate_code     = data$SUBSTRATE_CODE[i],
        morphology_code    = data$MORPHOLOGYCODE[i],
        substrate_cover_cm = data$SUBSTRATE_COVER_CM[i],
        location_code      = loc_code,
        dbase_type         = dbase_type,
        prod_dbase         = prod_dbase
      )
    }, error = function(e) {
      error_log <<- rbind(
        error_log,
        data.frame(
          row_index        = i,
          transect_id      = data$OCC_SITEID_TRANSECT[i], 
          substrate_code   = data$SUBSTRATE_CODE[i],
          error_message    = as.character(e$message),
          stringsAsFactors = FALSE
        )
      )
      return(NULL)
    })
    
    if (!is.null(calc_i)) {
      data$COLONY_PROD_G_YR[i]     <- calc_i$cp_i
      data$COLONY_PROD_G_YR_L95[i] <- calc_i$cp_l95_i
      data$COLONY_PROD_G_YR_U95[i] <- calc_i$cp_u95_i
    }
  }
  
  data <- data %>%
    mutate(OCC_SITEID_TRANSECT = paste(OCC_SITEID, CB_TRANSECTID, sep = "-")) %>%
    left_join(
      transect_summary %>%
        select(OCC_SITEID_TRANSECT, TRANSECT_TOTAL_SUBSTRATE_COVER_M),
      by = "OCC_SITEID_TRANSECT"
    )
  
  return(list(
    data = data,
    transect_summary = transect_summary,
    error_log = error_log
  ))
}