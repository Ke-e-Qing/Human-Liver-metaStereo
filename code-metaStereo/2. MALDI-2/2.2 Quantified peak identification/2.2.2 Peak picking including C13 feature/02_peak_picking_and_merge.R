# This code including two part: A.pickpeak_withunlabeled_matrix and B.overlapbymz (Merging multiple samples)
# Extract high-quality features from mass spectra by applying signal-to-noise (S/N), relative intensity, and FWHM thresholds, 
# followed by background noise filtering and cross-sample peak alignment.

#### A.pickpeak_withunlabeled_matrix

library(dplyr)

# Read matrix data (Only need to read once) - Note: These are unlabeled matrices
matrix_A1 <- read.csv('recalibration_export/fetal_liver_unlabeled_matrix1-OverviewSpectra.csv', 
                      sep = ';', comment.char = '#', header = TRUE)
matrix_B1 <- read.csv('recalibration_export/fetal_liver_unlabeled_matrix2-OverviewSpectra.csv', 
                      sep = ';', comment.char = '#', header = TRUE)

# Function: Calculate the maximum intensity within a ppm window in the matrix
calculate_matrix_maximum <- function(peak_mz, matrix_data, ppm_tolerance = 10) {
  tolerance <- peak_mz * ppm_tolerance / 1e6
  lower_bound <- peak_mz - tolerance
  upper_bound <- peak_mz + tolerance
  
  matrix_subset <- matrix_data[matrix_data$m.z >= lower_bound & matrix_data$m.z <= upper_bound, ]
  
  if (nrow(matrix_subset) > 0) {
    return(max(matrix_subset$intensities, na.rm = TRUE))
  } else {
    return(0)
  }
}

# Function: Filter peaks based on the 4 criteria defined in methods
filter_peaks <- function(data) {
  filtered <- data %>%
    filter(int_divide_matrix_maximum > 1.5,                 # Sample-to-unlabeled matrix ratio > 1.5
           sn > 10,                                         # S/N ratio > 10
           relative.intensity > 0.01,                      # Relative intensity > 0.01%
           FWHM < 50 * original_mz / 1e6)                   # FWHM < 50 ppm
  return(filtered)
}

# Setup input and output directories
input_dir <- "./recalibration_export"
output_dir <- "Fetal_filtered_withC13_data/"

if (!dir.exists(output_dir)) {
  dir.create(output_dir)
}

# Get all input files from the recalibration directory
input_files <- list.files(path = input_dir, pattern = "-OverviewSpectra_mzwithshift\\.csv$", full.names = TRUE)

# Loop through each sample file
for (file_path in input_files) {
  # Extract ID from filename
  file_name <- basename(file_path)
  id <- gsub("-OverviewSpectra_mzwithshift\\.csv$", "", file_name)
  
  cat("\nProcessing file:", file_name, "\n")
  cat("ID:", id, "\n")
  
  # Load peak data
  data <- read.csv(file_path)
  
  # Select and rename columns for consistency
  data <- data[, c(1, 2, 4, 5, 6, 7)]
  colnames(data) <- c('original_mz', 'recalibrated_mz','intensity', 'relative.intensity', 'sn', 'FWHM')
  
  # Calculate matrix maximum across both reference matrix files
  data$matrix_maximum <- sapply(data$recalibrated_mz, function(mz) {
    max(calculate_matrix_maximum(mz, matrix_A1), 
        calculate_matrix_maximum(mz, matrix_B1))
  })
  
  # Calculate intensity metrics relative to matrix background
  data$int_minus_matrix_maximum <- data$intensity - data$matrix_maximum
  data$int_divide_matrix_maximum <- data$intensity / data$matrix_maximum
  
  # Execute filtering criteria
  filtered_peaks <- filter_peaks(data)
  
  # Save filtered peak lists
  output_file <- paste0(output_dir, id, "_filtered_peaks.csv")
  write.csv(filtered_peaks, output_file, row.names = FALSE)
  
  cat("Filtered peaks saved to:", output_file, "\n")
  cat("Number of filtered peaks:", nrow(filtered_peaks), "\n")
}

cat("\nAll files processed successfully!\n")


#### B.overlapbymz (Merging multiple samples)

library(dplyr)

# Function to align peaks across multiple samples using a ppm threshold
merge_multiple_dataframes_ppm <- function(df_list, ppm_threshold = 10) {
  
  # Inner function to find a matching mz index within ppm tolerance
  find_match_ppm <- function(mz, target_df, ppm_threshold) {
    ppm_range <- mz * ppm_threshold / 1e6
    match_idx <- which(abs(target_df$mz - mz) < ppm_range)
    if (length(match_idx) > 0) {
      return(match_idx[1])  # Return first match found
    } else {
      return(NA)
    }
  }
  
  # Create a master list of all unique m/z values across all dataframes
  all_mz <- unique(unlist(lapply(df_list, function(df) df$mz)))
  merged_data <- data.frame(mz = sort(all_mz))
  
  # Iterate through each sample dataframe to create a binary presence/absence matrix
  for (i in seq_along(df_list)) {
    df_name <- paste0("sample_", i)  
    merged_data[[df_name]] <- 0  
    
    # Check each m/z in the master list against current sample
    for (j in 1:nrow(merged_data)) {
      mz_value <- merged_data$mz[j]
      match_idx <- find_match_ppm(mz_value, df_list[[i]], ppm_threshold)
      
      if (!is.na(match_idx)) {
        merged_data[[df_name]][j] <- 1
      }
    }
  }
  
  return(merged_data)
}

# Input directory for filtered data
input_dir <- "./Fetal_filtered_withC13_data/"
input_files <- list.files(path = input_dir, pattern = "_filtered_peaks\\.csv$", full.names = TRUE)

# Read filtered files into a list
df_list <- list()
for (i in seq_along(input_files)) {
  df <- read.csv(input_files[i])
  df$mz <- df$original_mz 
  df_list[[i]] <- df
}

# Generate the initial merged binary matrix
result <- merge_multiple_dataframes_ppm(df_list, ppm_threshold = 10)

# Function to group similar m/z values and select a representative median-closest value
group_by_relative_ppm <- function(values, ppm_threshold = 10) {
  values <- sort(values)
  groups <- list()
  current_group <- c(values[1])
  
  for (i in 2:length(values)) {
    diffs_ppm <- abs(current_group - values[i]) / current_group * 1e6
    if (all(diffs_ppm < ppm_threshold)) {
      current_group <- c(current_group, values[i])
    } else {
      groups <- append(groups, list(current_group))
      current_group <- c(values[i])
    }
  }
  groups <- append(groups, list(current_group))
  
  # Helper: Select the value in the group closest to the group median
  closest_to_median <- function(group) {
    med <- median(group)
    group[which.min(abs(group - med))]
  }
  
  result_mz <- sapply(groups, closest_to_median)
  return(result_mz)
}

# Recursive loop to converge all m/z values into stable clusters
mzlist <- result$mz
x_old <- group_by_relative_ppm(mzlist)
iteration_count <- 1

repeat {
  x_new <- group_by_relative_ppm(x_old)
  
  # Break loop if the length of the list remains the same (convergence)
  if (length(x_new) == length(x_old)) {
    break
  }
  
  x_old <- x_new
  iteration_count <- iteration_count + 1
}

print(paste("Converged in iterations:", iteration_count))

# Final unique m/z list
unique_mz_final <- x_new
write.csv(unique_mz_final, "unique_mzlist_byoriginalmz_allsample_withC13.csv")
