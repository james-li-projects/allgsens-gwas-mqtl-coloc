library(ggplot2)
library(dplyr)
library(broom)
library(tidyr)
library(data.table)

# import coloc results and extract colocalizing pairs
coloc_results <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv")
candidate_coloc_hits <- coloc_results %>% filter(PP.H4.abf>0.9)

###############################
# Summarizing all coloc pairs #
###############################
# identifying number of unique CpGs by tissue at novel loci
candidate_coloc_hits %>%
  group_by(combination) %>%
  summarise(n_unique_cpg = n_distinct(cpg_id), .groups = "drop")
# across all tissues
length(unique(candidate_coloc_hits$cpg_id))

# identifying number of unique loci by tissue
candidate_coloc_hits %>%
  group_by(combination) %>%
  summarise(n_unique_loci = n_distinct(loci), .groups = "drop")

######################################################
# Summarizing coloc pairs at novel and previous loci #
######################################################
# identifying colocalizing loci not previously implicated in GWAS
ideogram_loci <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/input/ideogram/input.tsv")
loci_gwas <- unique((ideogram_loci %>% filter(phenotype=="Prior GWAS loci"))$annotation)
novel_loci_df <- candidate_coloc_hits %>% filter(!(loci %in% loci_gwas))
previous_loci_df <- candidate_coloc_hits %>% filter(loci %in% loci_gwas)

#########################################
# assembling summary table for novel loci
summary_tbl_novel <- novel_loci_df %>%
  mutate(
    tissue_code = recode(
      combination,
      "GTEx_colon" = "C",
      "GTEx_lung"  = "L",
      "GTEx_wb"    = "WB",
      .default = NA_character_
    )
  ) %>%
  group_by(loci) %>%
  summarise(
    Tissues = {
      # order as C, L, WB when present
      present <- c("C","L","WB")[c("C","L","WB") %in% unique(na.omit(tissue_code))]
      paste(present, collapse = ", ")
    },
    n_cpg = n_distinct(cpg_id),
    PP4_range = {
      rng <- range(PP.H4.abf, na.rm = TRUE)
      paste0(format(round(rng[1], 3), nsmall = 3), "-", format(round(rng[2], 3), nsmall = 3))
    },
    .groups = "drop"
  ) %>%
  arrange(loci)
summary_tbl_novel

# outputting this table
write.table(summary_tbl_novel,file="/gpfs/data/pierce-lab/james.li/AllgSens/output/summarytable_novel.tsv",quote=F,col.names=T,row.names=F,sep="\t")

#########################################
# assembling summary table for previous loci
summary_tbl_previous <- previous_loci_df %>%
  mutate(
    tissue_code = recode(
      combination,
      "GTEx_colon" = "C",
      "GTEx_lung"  = "L",
      "GTEx_wb"    = "WB",
      .default = NA_character_
    )
  ) %>%
  group_by(loci) %>%
  summarise(
    Tissues = {
      # order as C, L, WB when present
      present <- c("C","L","WB")[c("C","L","WB") %in% unique(na.omit(tissue_code))]
      paste(present, collapse = ", ")
    },
    n_cpg = n_distinct(cpg_id),
    PP4_range = {
      rng <- range(PP.H4.abf, na.rm = TRUE)
      paste0(format(round(rng[1], 3), nsmall = 3), "-", format(round(rng[2], 3), nsmall = 3))
    },
    .groups = "drop"
  ) %>%
  arrange(loci)
summary_tbl_previous

# outputting this table
write.table(summary_tbl_previous,file="/gpfs/data/pierce-lab/james.li/AllgSens/output/summarytable_previous.tsv",quote=F,col.names=T,row.names=F,sep="\t")

################################
# identifying number of unique CpGs by tissue at novel loci
novel_loci_df %>%
  group_by(combination) %>%
  summarise(n_unique_cpg = n_distinct(cpg_id), .groups = "drop")

# identifying number of unique loci by tissue at novel loci
novel_loci_df %>%
  group_by(combination) %>%
  summarise(n_unique_cpg = n_distinct(loci), .groups = "drop")

################################
# identifying number of unique CpGs by tissue at previous loci
previous_loci_df %>%
  group_by(combination) %>%
  summarise(n_unique_cpg = n_distinct(cpg_id), .groups = "drop")

# identifying number of unique loci by tissue at previous loci
previous_loci_df %>%
  group_by(combination) %>%
  summarise(n_unique_cpg = n_distinct(loci), .groups = "drop")


summary_tbl_novel
summary_tbl_previous



candidate_coloc_hits %>% filter(loci=="22q12.3") %>% select(combination,cpg_id,PP.H4.abf)
candidate_coloc_hits %>% filter(loci=="11q12.2") %>% select(combination,cpg_id,PP.H4.abf)
candidate_coloc_hits %>% filter(loci=="11q13.1") %>% select(combination,cpg_id,PP.H4.abf)








