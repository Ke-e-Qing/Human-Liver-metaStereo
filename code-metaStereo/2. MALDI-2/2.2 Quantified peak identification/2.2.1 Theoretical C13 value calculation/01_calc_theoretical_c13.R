# Calculate the theoretical m/z values for universally C13 metabolites based on their chemical formulas and carbon atom counts 
# to serve as a reference for isotopic feature identification.

library(dplyr)
library(tidyr)
library(stringr)

calculate_C13_mz <- function(df) {
  
  library(dplyr)
  
  # Function to calculate C13 theoretical adduct m/z
  calculate_C13_adduct_mz <- function(formulas, adduct_masses) {
    # Split multiple formulas and adduct masses
    formula_list <- strsplit(formulas, " / ")[[1]]
    adduct_mass_list <- as.numeric(strsplit(adduct_masses, " / ")[[1]])
    
    # Calculate C13 adduct m/z for each formula
    C13_adduct_mz <- mapply(function(formula, adduct_mass) {
      # Count the number of carbon atoms in the formula
      num_C <- as.numeric(gsub(".*C([0-9]+).*", "\\1", formula))  # Extract number of carbon atoms
      num_C <- ifelse(is.na(num_C), 1, num_C)  # If no explicit number, assume 1 carbon atom
      
      if (num_C == 0) {
        return(NA)  # If no carbon atoms, return NA
      }
      
      # Calculate C13 adduct m/z
      return(adduct_mass + (num_C * 1.003355))
    }, formula_list, adduct_mass_list)
    
    # Return the results as a string, separating multiple values by "/"
    return(paste(C13_adduct_mz, collapse = " / "))
  }
  
  # Apply the function to each row of the data frame
  df <- df %>%
    rowwise() %>%
    mutate(C13_theoretical_adduct_mz = calculate_C13_adduct_mz(formula, adduct_mass)) %>%
    ungroup()
  
  df <- df %>%
    select(query_mass, formula, name, adduct_mass, ppm, C13_theoretical_adduct_mz,everything())
  
  
  # View the result
  return(df)
}

# Calculate C13 m/z based on C12 m/z and formula
cts=read.csv("DEVELOPMENT_all_samples_process.csv",row.names = 1)

cts2=calculate_C13_mz(cts)
cts2 <- cts2 %>%
  select(query_mass,original_mz, formula, name, adduct_mass, ppm, C13_theoretical_adduct_mz)


write.csv(cts2,"DEVELOPMENT_all_samples_allpeak_withC13.csv")


# Create Long Format (Split rows for matching)
# This expands peaks with multiple potential annotations into individual rows

df <- cts2 %>%
  select(original_mz,C13_theoretical_adduct_mz)


result <- df %>%
  separate_rows(C13_theoretical_adduct_mz, sep = "/") %>%  
  mutate(
    C13_theoretical_adduct_mz = as.numeric(str_trim(C13_theoretical_adduct_mz))
  )

result
write.csv(result,"DEVELOPMENT_all_samples_allpeak_withC13_split.csv")
