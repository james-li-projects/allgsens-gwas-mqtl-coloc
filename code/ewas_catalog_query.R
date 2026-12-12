library(data.table)
library(dplyr)

# importing the EWAS catalog
ewas_catalog <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/ewascatalog-results.txt.gz")
setDT(ewas_catalog)

############################################
# Defining CpG lists: coloc vs. background #
############################################
coloc_results <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv")
candidate_coloc_hits <- coloc_results %>% filter(PP.H4.abf>0.9)

# specifying sig.cpg
sig.cpg <- unique(candidate_coloc_hits$cpg_id)

# importing DNAm data to identify background CpGs
load("/gpfs/data/pierce-lab/james.li/imQTL/data/GTEx/methylation/noob_final_BMIQ_colon_2-6-2021.RData")
all.cpg<-row.names(noob_final_BMIQ_colon)

# -----------------------------
# 1) Define StudyID -> phenotype map
#    (short phenotype labels)
# -----------------------------
pheno_map <- data.table(
  StudyID = c(
    # atopic/allergic asthma
    "33173928_Yan-Q_atopic_asthma_meta-analysis",
    "31300640_Cardenas-A_allergic_asthma",
    
    # atopy/allergy (general)
    "26292806_atopy_discovery",
    "26292806_atopy_replication",
    "32795589_Kyung-WK_atopy_discovery",
    "33338541_Xu-CJ_allergy_meta-analysis",
    
    # food allergy
    "27236499_cow_milk_allergy_discovery",
    
    # urticaria
    "34539625_Qi,-Y_chronic_spontaneous_urticaria",
    
    # eosinophilia
    "32795589_Kyung-WK_eosinophilia_discovery",
    
    # rheumatoid arthritis
    "23334450_rheumatoid_arthritis",
    "28475762_rheumatoid_arthritis_discovery",
    "28475762_rheumatoid_arthritis_discovery_and_replication",
    "23334450_Battram-T_rheumatoid_arthritis_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse42861",
    
    # SLE / lupus nephritis / autoantibodies
    "28074145_lupus_nephritis_vs_lupus_without_nephritis_discovery",
    "26192630_autoantibody_production_in_systemic_lupus_erythematosus_combined",
    "26192630_autoantibody_production_in_systemic_lupus_erythematosus_discovery",
    "26192630_autoantibody_production_in_systemic_lupus_erythematosus_replication",
    "26192630_autoantibody_production_in_systemic_lupus_erythematosus_linear_regression_model",
    
    # Sjogren
    "26857698_primary_sjogrens_syndrome_whole_blood",
    
    # IBD / Crohn / UC
    "27886173_inflammatory_bowel_disease",
    "30779925_Somineni-H_crohn_s_disease",
    "30779925_Somineni-H_crohn_s_disease_inflammatory_crohn_s_disease",
    "27886173_Battram-T_ulcerative_colitis_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse87640",
    "27886173_Battram-T_crohn_s_disease_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse87640",
    "27886173_Battram-T_inflammatory_bowel_disease_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse87640",
    
    # MS
    "29921915_Battram-T_multiple_sclerosis_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse106648",
    
    # Graves
    "26459776_Battram-T_graves__disease_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse71955",
    
    # psoriasis
    "26743604_Battram-T_psoriasis_ewas_catalog_re-analysis_of_geo_data__geo_accession_id_is_gse73894",
    
    # IgA nephropathy
    "33319642_Lin-Y_iga_nephropathy",
    
    # type 1 diabetes
    "27898055_type_1_diabetes",
    
    # serum IgE
    "28069425_total_serum_ige_discovery",
    "28069425_total_serum_ige_discovery_adjusted_for_cell_counts",
    "28069425_total_serum_ige_puerto_ricans_only",
    "28069425_total_serum_ige_puerto_ricans_only_adjusted_for_cell_counts",
    "26292806_high_serum_immunoglobulin_e"
  ),
  phenotype = c(
    # atopic/allergic asthma
    "allergic_asthma","allergic_asthma",
    
    # atopy/allergy (general)
    "atopy_allergy","atopy_allergy","atopy_allergy","atopy_allergy",
    
    # food allergy
    "cow_milk_allergy",
    
    # urticaria
    "urticaria",
    
    # eosinophilia
    "eosinophilia",
    
    # rheumatoid arthritis
    "rheumatoid_arthritis","rheumatoid_arthritis","rheumatoid_arthritis","rheumatoid_arthritis",
    
    # SLE / lupus nephritis / autoantibodies
    "sle_autoantibodies","sle_autoantibodies","sle_autoantibodies","sle_autoantibodies","sle_autoantibodies",
    
    # Sjogren
    "sjogren",
    
    # IBD / Crohn / UC
    "ibd","ibd","ibd","ibd","ibd","ibd",
    
    # MS
    "multiple_sclerosis",
    
    # Graves
    "graves",
    
    # psoriasis
    "psoriasis",
    
    # IgA nephropathy
    "iga_nephropathy",
    
    # type 1 diabetes
    "type1_diabetes",
    
    # serum IgE
    "serum_ige","serum_ige","serum_ige","serum_ige","serum_ige"
  )
)

# -----------------------------
# 2) Join + select desired columns
#    Output columns: CpG, phenotype, StudyID, Beta, P
# -----------------------------
immune_cpg_df <- merge(
  ewas_catalog[, .(CpG, StudyID, Beta, P)],
  pheno_map,
  by = "StudyID",
  all = FALSE
)[, .(CpG, phenotype, StudyID, Beta, P)]

# (optional) de-duplicate exact repeats
immune_cpg_df <- unique(immune_cpg_df)

# preview
immune_cpg_df[]
# or: head(immune_cpg_df)

###########################################
joined_df <- inner_join(candidate_coloc_hits,immune_cpg_df %>% rename(cpg_id=CpG),by=c("cpg_id"),relationship="many-to-many") 

joined_df <- joined_df %>%
  select(loci,combination,cpg_id,rsid,variant_id,beta_gwas,gwas_p,beta_mqtl,Beta,P,phenotype,StudyID)

unique(joined_df$phenotype)
unique(joined_df$StudyID)

library(data.table)

mqtl_dir <- "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows"

setDT(joined_df)
joined_df[, pval_nominal := NA_real_]

for (i in seq_len(nrow(joined_df))) {
  
  comb <- joined_df[i, combination]
  cpg  <- joined_df[i, cpg_id]          # will match phenotype_id in file
  vid  <- joined_df[i, variant_id]      # colon-delimited, matches file variant_id
  
  vid_u <- gsub(":", "_", vid, fixed = TRUE)
  f <- file.path(mqtl_dir, paste0(comb, "_", cpg, "_", vid_u, ".tsv"))
  
  if (!file.exists(f)) next
  
  p <- tryCatch({
    dt <- fread(f, showProgress = FALSE)
    
    val <- dt[phenotype_id == cpg & variant_id == vid, pval_nominal]
    
    if (length(val) == 0) NA_real_ else val[1]   # or min(val) if you want
  }, error = function(e) NA_real_)
  
  joined_df[i, pval_nominal := p]
}

joined_df <- joined_df %>%
  select(loci,combination,cpg_id,rsid,variant_id,beta_gwas,gwas_p,beta_mqtl,pval_nominal,phenotype,StudyID,Beta,P) 
write.table(joined_df,file="/gpfs/data/pierce-lab/james.li/AllgSens/output/ewas_catalog_hits.tsv",quote=F,col.names=T,row.names=F,sep="\t")

###########################################
library(data.table)

setDT(immune_cpg_df)

# phenotypes to test (exclude type1_diabetes)
phenos_to_test <- setdiff(unique(immune_cpg_df$phenotype), "type1_diabetes")

# ensure uniqueness
all_set <- unique(all.cpg)
sig_set <- unique(sig.cpg)

fisher_results <- rbindlist(
  lapply(phenos_to_test, function(ph) {
    
    ph_cpg <- unique(immune_cpg_df[phenotype == ph, CpG])
    
    # 2x2 components
    a <- sum(sig_set %in% ph_cpg)                                     # sig & phenotype
    b <- sum(sig_set %in% all_set) - a                                # sig & not phenotype
    c <- sum(all_set %in% ph_cpg) - a                                 # not sig & phenotype
    d <- length(all_set) - a - b - c                                  # not sig & not phenotype
    
    mat <- matrix(
      c(a, b, c, d),
      nrow = 2, byrow = TRUE,
      dimnames = list(Sig = c("Yes","No"), Phenotype = c("Yes","No"))
    )
    
    ft <- fisher.test(mat)
    
    # OR and CI on OR scale
    OR    <- as.numeric(ft$estimate)
    OR_CI <- as.numeric(ft$conf.int)
    
    # logOR and CI on log scale
    logOR    <- log(OR)
    logOR_CI <- log(OR_CI)
    
    data.table(
      phenotype = ph,
      OR = OR,
      OR_LCI_95 = OR_CI[1],
      OR_UCI_95 = OR_CI[2],
      logOR = logOR,
      logOR_LCI_95 = logOR_CI[1],
      logOR_UCI_95 = logOR_CI[2],
      p_value = ft$p.value,
      a_sig_and_pheno = a,
      b_sig_not_pheno = b,
      c_not_sig_pheno = c,
      d_not_sig_not_pheno = d
    )
  }),
  use.names = TRUE
)

setorder(fisher_results, p_value)
fisher_results


###########################################
library(data.table)
library(ggplot2)

setDT(fisher_results)

# --------------------------------------------------
# 1) Keep only finite ORs and CIs
# --------------------------------------------------
plot_df <- fisher_results[
  is.finite(OR) & is.finite(OR_LCI_95) & is.finite(OR_UCI_95) &
    OR > 0 & OR_LCI_95 > 0 & OR_UCI_95 > 0
]

# --------------------------------------------------
# 2) Publication-quality phenotype labels
# --------------------------------------------------
label_map <- c(
  sjogren              = "Primary Sjogren's syndrome",
  allergic_asthma      = "Allergic asthma",
  rheumatoid_arthritis = "Rheumatoid arthritis",
  eosinophilia         = "Eosinophilia",
  ibd                  = "Inflammatory bowel disease",
  atopy_allergy        = "Atopy/allergy (general)"
)

plot_df[, phenotype_pub := fifelse(
  phenotype %chin% names(label_map),
  label_map[as.character(phenotype)],
  as.character(phenotype)
)]

# --------------------------------------------------
# 3) Order phenotypes by OR
# --------------------------------------------------
plot_df[, phenotype_pub := factor(
  phenotype_pub,
  levels = plot_df[order(OR)]$phenotype_pub
)]

# --------------------------------------------------
# 4) Create OR (95% CI) label
# --------------------------------------------------
plot_df[, or_label := sprintf("%.2f (%.2f-%.2f)", OR, OR_LCI_95, OR_UCI_95)]

# --------------------------------------------------
# 5) Forest plot (log-scaled OR axis) + fix label cutoff
# --------------------------------------------------
out_png <- "/gpfs/data/pierce-lab/james.li/AllgSens/output/ewas_catalog_enrichment.png"

xmax <- max(plot_df$OR_UCI_95) * 1.35

p <- ggplot(plot_df, aes(x = OR, y = phenotype_pub)) +
  geom_vline(xintercept = 1, linetype = "dotted") +
  geom_errorbarh(aes(xmin = OR_LCI_95, xmax = OR_UCI_95), height = 0.2) +
  geom_point(size = 2) +
  geom_text(
    aes(x = OR_UCI_95 * 1.25, label = or_label),
    hjust = 0,
    size = 3
  ) +
  scale_x_log10(limits = c(min(plot_df$OR_LCI_95) * 0.8, xmax)) +
  coord_cartesian(clip = "off") +
  theme_classic() +
  theme(
    plot.margin = margin(5.5, 80, 5.5, 5.5)  # extra right margin so labels aren't cut
  ) +
  labs(x = "Odds ratio", y = NULL)

# --------------------------------------------------
# 6) Save high-resolution PNG
# --------------------------------------------------
ggsave(
  filename = out_png,
  plot = p,
  width = 6,
  height = max(3, 0.45 * nrow(plot_df)),
  units = "in",
  dpi = 600
)

