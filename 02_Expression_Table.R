############################
#--- Set up environment ---#
############################
library(tidyverse)
library(Seurat)

###################
#--- Load data ---#
###################
obj_subset <- readRDS("Bi_Seurat_Subset.rds")
patient_meta <- read_delim("Patient_Meta_Information.txt")

####################################################
#--- Investigate expression of gene of interest ---#
####################################################
res <- "RNA_snn_res.0.05" 
Idents(obj_subset) <- res

##################################
#--- Make an expression table ---#
##################################

# Get NR1H4 expression in cells and the clusters they appear in 
df <- FetchData(
  obj_subset, 
  vars = c("NR1H4", res)
)

colnames(df) <- c("NR1H4", "Cluster")

df$Cell <- rownames(df)

# Add meta information
df <- df %>%
  mutate(
    Patient = sub("^.*\\.","",Cell)
  ) %>%
  mutate(Patient = toupper(Patient))

df <- df %>%
  left_join(
    patient_meta, 
    by = c("Patient" = "donor_id")
  )

# Calculate NR1H4 mean among cells independently for each cluster and assign high/low
df <- df %>%
  group_by(Cluster) %>%
  mutate(
    NR1H4_mean = mean(NR1H4, na.rm = TRUE),
    
    NR1H4_group = case_when(
      NR1H4 > NR1H4_mean ~ "NR1H4-high",
      TRUE ~ "NR1H4-low"
    )
  ) %>%
  ungroup()

counts <- df %>%
  dplyr::count(Cluster, NR1H4_group) %>%
  group_by(Cluster) %>%
  mutate(
    percent = 100 * n / sum(n)
  ) %>%
  ungroup()

counts

###############################
#--- Save expression table ---#
###############################
write_delim(
  df, 
  file = "NR1H4_Expression_Res_0.05.txt"
)
