library(data.table)
library(ggplot2)
library(ggrepel)
library(dplyr)

# ============================================================
# FACETED LOCUS PLOT (GWAS on top, mQTL on bottom)
# - X axis: genomic position (Mb)
# - Y axis: -log10(p)
# - Point color: effect sign (red = positive, blue = negative)
# - Lead SNP: diamond, color-coded by effect sign in each panel
# - Lead SNP label: rsID from GWAS, with connector line
# - Solid light purple vertical line at CpG position (current_cpg_pos)
# - Output: high-quality PNG
# ============================================================

# import cpg position file
manifest <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/infinium-methylationepic-v-1-0-b5-manifest-file.csv")
manifest_subset <- manifest[, .(Name, Start_hg38, End_hg38)]
manifest_cpg_pos <- manifest_subset %>%
  rename(cpg_id = Name) %>%
  mutate(cpg_pos_hg38 = (Start_hg38 + End_hg38) / 2) %>%
  select(-Start_hg38, -End_hg38)

# importing annotated gwas sumstats
sumstats_annotated_hg38 <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/input/sumstats_annotated_hg38.tsv") %>%
  dplyr::rename(rsid = MarkerName, gwas_p = `P-value`) %>%
  select(variant_id, rsid, gwas_p)

# Misc code to extract locus and pp4 for a given tested combination
# (candidate_coloc_hits %>% filter(combination==paste0("GTEx_",current_tissue),cpg_id==current_cpg,variant_id==gsub("_", ":", current_lead_variant)))$loci
# (candidate_coloc_hits %>% filter(combination==paste0("GTEx_",current_tissue),cpg_id==current_cpg,variant_id==gsub("_", ":", current_lead_variant)))$PP.H4.abf

# ------------------ user inputs ------------------
# top coloc pp4
current_lead_variant <- "chr11_76588605_C_A"
current_cpg <- "cg10400081"
current_tissue <- "colon"
# chr11:76339553-76838469

# high coloc pp4 in lung, whole blood, and colon
current_lead_variant <- "chr14_68283210_G_A"
current_cpg <- "cg18825221"
current_tissue <- "lung"
# chr14:68033447-68533115

# eqtm variant, also identified in allergic sensitization EWAS
current_lead_variant <- "chr11_64338457_G_A"
current_cpg <- "cg06202053"
current_tissue <- "colon"
# chr11:64088604-64588300

# interesting allergy related gene
current_lead_variant <- "chr22_36914004_G_A"
current_cpg <- "cg21209356"
current_tissue <- "lung"
# chr22:36664307-37162316

# ----------------- importing files -----------------
WINDOW <- 250000  # center plot around lead +/- WINDOW bp

tmp_mqtl_window <- fread(paste0(
  "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows/GTEx_",
  current_tissue, "_", current_cpg, "_", current_lead_variant, ".tsv"
))

tmp_gwas_window <- fread(paste0(
  "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_gwas_windows/",
  current_lead_variant, ".tsv"
))

tmp_gwas_window <- inner_join(tmp_gwas_window, sumstats_annotated_hg38, by = c("variant_id"))

# tmp_mqtl_window columns used: POS, pval_nominal, slope
# tmp_gwas_window columns used: variant_id, gwas_p, GWAS_beta, rsid

# ------------------ parse lead variant ------------------
lead_variant_colon <- gsub("_", ":", current_lead_variant)
lead_pos <- as.integer(tstrsplit(lead_variant_colon, ":", fixed = TRUE)[[2]])

# Get rsID for the lead SNP from GWAS window by exact variant_id match
lead_rsid <- as.data.table(tmp_gwas_window)[variant_id == lead_variant_colon, unique(rsid)]
stopifnot(length(lead_rsid) >= 1)
lead_rsid <- lead_rsid[1]

# ------------------ obtain cpg position ------------------
current_cpg_pos <- (manifest_cpg_pos %>% filter(cpg_id == current_cpg))$cpg_pos_hg38
current_cpg_pos <- as.numeric(current_cpg_pos)
stopifnot(length(current_cpg_pos) >= 1)
current_cpg_pos <- current_cpg_pos[1]

# ------------------ prep mQTL plotting data ------------------
mqtl_dt <- as.data.table(tmp_mqtl_window)[
  , .(
    POS    = as.integer(POS),
    pval   = as.numeric(pval_nominal),
    effect = as.numeric(slope),
    panel  = "mQTL"
  )
][!is.na(POS) & !is.na(pval) & pval > 0]

mqtl_dt[, neglog10p := -log10(pval)]
mqtl_dt[, color := fifelse(effect >= 0, "red", "blue")]

# ------------------ prep GWAS plotting data ------------------
gwas_dt <- as.data.table(tmp_gwas_window)
gwas_dt[, POS := as.integer(tstrsplit(variant_id, ":", fixed = TRUE)[[2]])]

gwas_dt <- gwas_dt[
  , .(
    POS    = POS,
    pval   = as.numeric(gwas_p),
    effect = as.numeric(GWAS_beta),
    panel  = "GWAS"
  )
][!is.na(POS) & !is.na(pval) & pval > 0]

gwas_dt[, neglog10p := -log10(pval)]
gwas_dt[, color := fifelse(effect >= 0, "red", "blue")]

# ------------------ combine for stable faceting ------------------
plot_dt <- rbindlist(list(gwas_dt, mqtl_dt), use.names = TRUE, fill = TRUE)

# pretty facet labels (MINIMAL CHANGE)
tissue_pretty <- dplyr::case_when(
  current_tissue == "lung"  ~ "Lung",
  current_tissue == "colon" ~ "Colon",
  current_tissue %in% c("wb", "whole_blood", "whole blood", "wholeblood") ~ "Whole Blood",
  TRUE ~ current_tissue
)

panel_gwas <- "Allergic sensitization GWAS associations"
panel_mqtl <- paste0(tissue_pretty, " ", current_cpg, " mQTL associations")

plot_dt[, panel := fifelse(panel == "GWAS", panel_gwas,
                           fifelse(panel == "mQTL", panel_mqtl, panel))]
plot_dt[, panel := factor(panel, levels = c(panel_gwas, panel_mqtl))]

# ------------------ lead SNP rows (exact POS match in each panel) ------------------
lead_dt <- plot_dt[POS == lead_pos]

# Ensure we have one lead point per panel
stopifnot(all(c(panel_gwas, panel_mqtl) %in% as.character(lead_dt$panel)))

lead_dt <- lead_dt[
  , .(
    POS,
    neglog10p,
    panel,
    diamond_fill = color,   # diamond fill should match red/blue sign
    label = lead_rsid
  )
]

# ------------------ convert positions to Mb for plotting ------------------
plot_dt[, POS_Mb := POS / 1e6]
lead_dt[, POS_Mb := POS / 1e6]
lead_pos_Mb <- lead_pos / 1e6
WINDOW_Mb   <- WINDOW / 1e6

# CpG position in Mb for vertical line
current_cpg_pos_Mb <- current_cpg_pos / 1e6

# ------------------ plot ------------------
p <- ggplot(plot_dt, aes(x = POS_Mb, y = neglog10p)) +
  # solid light purple CpG position line
  geom_vline(
    xintercept = current_cpg_pos_Mb,
    linewidth = 2,
    linetype = "solid",
    color = "plum2"
  ) +
  
  # all points
  geom_point(aes(color = color), size = 2.8, alpha = 0.85) +
  
  # lead SNP diamond (color-coded by sign per panel)
  geom_point(
    data = lead_dt,
    aes(x = POS_Mb, y = neglog10p, fill = diamond_fill),
    inherit.aes = FALSE,
    shape = 23,            # filled diamond
    size = 5.2,
    stroke = 1.0,
    color = "black"
  ) +
  scale_fill_identity() +
  
  # lead SNP rsID label with connector
  geom_label_repel(
    data = lead_dt,
    aes(x = POS_Mb, y = neglog10p, label = label),
    inherit.aes = FALSE,
    size = 3.9,
    box.padding = 0.35,
    point.padding = 0.35,
    min.segment.length = 0,
    segment.size = 0.5,
    label.size = 0.35,
    fill = "white",
    color = "black"
  ) +
  
  # facets (GWAS on top, mQTL on bottom) with strip on top
  facet_wrap(~panel, ncol = 1, scales = "free_y", strip.position = "top") +
  
  # point colors (red/blue already computed)
  scale_color_identity() +
  
  # labels + centered locus view
  labs(x = paste0("Position on Chromosome ",gsub("chr","",tstrsplit(lead_variant_colon, ":", fixed = TRUE)[[1]])," (Mb)"), y = expression(-log[10](p))) +
  coord_cartesian(xlim = c(lead_pos_Mb - WINDOW_Mb, lead_pos_Mb + WINDOW_Mb)) +
  
  # styling
  theme_classic(base_size = 13) +
  theme(
    strip.placement = "outside",
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text = element_text(face = "bold", size=13),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.spacing = unit(0.9, "lines"),
    axis.text  = element_text(size = 13)
  )

# ------------------ save ------------------
out_png <- file.path(
  "/gpfs/data/pierce-lab/james.li/AllgSens/output/regional_plots",
  paste0(current_lead_variant, "_", current_cpg, "_", current_tissue, ".png")
)

ggsave(out_png, p, width = 10, height = 5, units = "in", dpi = 600, bg = "white")

print(paste0(
  "Genomic Range (Position): ",
  tstrsplit(lead_variant_colon, ":", fixed = TRUE)[[1]],
  ":",
  min(plot_dt$POS),
  "-",
  max(plot_dt$POS)
))
