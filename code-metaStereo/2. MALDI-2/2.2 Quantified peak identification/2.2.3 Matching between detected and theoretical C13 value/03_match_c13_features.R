# Align the filtered sample peaks with theoretical C13 masses using a 10 ppm tolerance 
# to identify and validate quantifiable isotopic features for subsequent pixel-wise normalization.

library(dplyr)
library(stringr)

# 1. Load Input Data ------------------------------------------------------

# Load theoretical C13 peaks (split version)
isotope_data_split <- read.csv("../2.2.1 Theoretical C13 value calculation/DEVELOPMENT_all_samples_allpeak_withC13_split.csv", row.names = 1)

# Load unique detected peaks from samples
detected_unique_peaks <- read.csv("../2.2.2 Peak picking including C13 feature/unique_mzlist_byoriginalmz_allsample_withC13.csv", row.names = 1)

# Prepare lists for matching
theoretical_mz_filtered <- as.numeric(isotope_data_split$C13_theoretical_adduct_mz)
detected_mz_filtered <- detected_unique_peaks$x

# 2. Matching Function (UNTOUCHED) ----------------------------------------

match_mz <- function(theoretical_mz, detected_mz, ppm_threshold = 10) { # 改成10ppm
  # Initialize a data frame to store the results
  matched_results <- data.frame(
    Theoritical_adduct_mz = numeric(),
    Detected_mz = numeric(),
    ppm = numeric()
  )
  
  for (theor_mz in theoretical_mz) {
    # Calculate the difference and ppm for all detected mz values
    ppm_values <- abs(detected_mz - theor_mz) / theor_mz * 1e6
    
    # Find those that meet the ppm threshold
    matches <- which(ppm_values < ppm_threshold)
    
    if (length(matches) > 0) {
      # Append matched values to the result data frame
      matched_results <- rbind(
        matched_results,
        data.frame(
          Theoritical_adduct_mz = rep(theor_mz, length(matches)),
          Detected_mz = detected_mz[matches],
          ppm = ppm_values[matches]
        )
      )
    }
  }
  
  # rm duplicates
  df_unique <- matched_results %>%
    group_by(Theoritical_adduct_mz) %>%
    filter(ppm == min(ppm)) %>%    # Keep row with smallest ppm for each unique 'Theoritical_adduct_mz'
    distinct() %>%                 # Remove any fully duplicated rows
    ungroup()
  
  return(df_unique)
}

# 3. Run Matching ---------------------------------------------------------

# Apply matching function
match_results <- match_mz(theoretical_mz_filtered, detected_mz_filtered)

# Rename columns for clarity
colnames(match_results) <- c("C13_theoretical_adduct_mz", "Detected_tissue_13C_mz", "ppm_13C")

# 4. Process and Merge Results --------------------------------------------

# Prepare split data for merging (Original MZ and Theoretical C13)
isotope_mapping <- isotope_data_split[, c(2, 1)] # original_mz and C13_theoretical_adduct_mz

# Merge matches with original peak mapping
merged_matches <- merge(isotope_mapping, match_results, by = 1, all = TRUE, sort = TRUE)
merged_matches <- merged_matches[, c(2, 1, 3, 4)] # Reorder: original_mz, Theoretical, Detected, PPM

# Collapse multiple potential isotope matches into a single string per peak
collapsed_summary <- merged_matches %>%
  group_by(original_mz) %>%
  summarise(
    C13_theoretical_adduct_mz = if(all(is.na(C13_theoretical_adduct_mz))) NA_character_
    else paste(unique(na.omit(C13_theoretical_adduct_mz)), collapse = " / "),
    Detected_tissue_13C_mz = if(all(is.na(Detected_tissue_13C_mz))) NA_character_
    else paste(unique(na.omit(Detected_tissue_13C_mz)), collapse = " / "),
    ppm_13C = if(all(is.na(ppm_13C))) NA_character_
    else paste(unique(na.omit(ppm_13C)), collapse = " / "),
    .groups = "drop"
  )

# 5. Final Table Creation -------------------------------------------------

# Load original peak list (Wide format with all annotations)
full_peak_list <- read.csv("../2.2.1 Theoretical C13 value calculation/DEVELOPMENT_all_samples_allpeak_withC13.csv", row.names = 1)
full_peak_list <- full_peak_list[, c(2, 1, 3:6)] # Reorder columns for consistency

# Merge the quantitative matching results back into the full table
final_quant_table <- merge(full_peak_list, collapsed_summary, by = 1, all = TRUE, sort = TRUE)

# Export results
write.csv(final_quant_table, "DEVELOPMENT_all_samples_allpeak_withquantitative_10ppm.csv", row.names = FALSE)

message("Matching process completed successfully.")
