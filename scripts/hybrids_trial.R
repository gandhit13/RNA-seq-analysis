library(DESeq2)
library(dplyr)
library(readr)
library(stringr)
library(ggplot2)
setwd("/nesi/nobackup/ga02470/rnaseq_map")


# Load counts for hybrids & cli ---------------------------------------------

count_files <- list.files(
  path = "./counts",
  pattern = "_gene_counts.txt$",
  full.names = TRUE
)

read_and_clean_raw_counts <- function(file_path){
  
  # 1. Read file
  raw_df <- read_delim(file_path, delim = "\t", comment = "#")
  
  # 2. Extract BAM columns
  bam_cols <- colnames(raw_df)[7:ncol(raw_df)]
  
  # 3. Extract clean sample names
  new_names <- str_extract(bam_cols, "[A-Z]{3}-[A-Z]{2}-[A-Z]-[0-9]+")
  
  # 4. Replace column names
  colnames(raw_df)[7:ncol(raw_df)] <- new_names
  
  # 5. Keep only count columns
  count_df <- raw_df %>% dplyr::select(7:ncol(raw_df))
  
  # 6. Set rownames
  rownames(count_df) <- raw_df$Geneid
  
  # 7. Convert to matrix
  count_mat <- as.matrix(count_df)
  
  return(count_mat)
}

# Apply fn to all files automatically 
count_list <- lapply(count_files, read_and_clean_raw_counts)
names(count_list) <- basename(count_files) %>% str_remove("_gene_counts.txt")
names(count_list)
## Note: this gives a list of matrices
## to access a dataset e.g.: count_list[["axg_A1"]]


# Pick one hap per lineage ------------------------------------------------

## Note: concatenated axg_B and axg_A3 for downstream analysis 
raw_counts <- count_list[c("axg_A1", "axg_A3_B", "axi_A", "axi_B",
                           "axp_A1", "axp_B", "axx_A1", "cli")]















