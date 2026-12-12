###########################
# Load required libraries #
###########################
library(ggplot2)
library(dplyr)
library(broom)
library(tidyr)
library(data.table)

############################################
# Defining CpG lists: coloc vs. background #
############################################
coloc_results <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv")
candidate_coloc_hits <- coloc_results %>% filter(PP.H4.abf>0.9)

# specifying sig.cpg
sig.cpg <- unique(candidate_coloc_hits$cpg_id)

# obtaining list of all.cpg
mQTL_cpg_list <- c()
setwd(paste0("/gpfs/data/pierce-lab/james.li/imQTL/output/GTEx/mQTL/top_assoc"))
file_list <- list.files()[ 
  grepl("\\.cis_qtl\\.txt\\.gz$", list.files()) & 
    grepl("colon|lung|wb", list.files())
]
for (file_name in file_list) {
  print(file_name)
  tmp_df <- fread(file_name)
  tmp_df <- tmp_df %>% mutate(pval_adj_bh=p.adjust(pval_beta,method="fdr")) %>% filter(pval_adj_bh < 0.05)
  mQTL_cpg_list <- c(mQTL_cpg_list,tmp_df$phenotype_id)
}
all.cpg<-unique(mQTL_cpg_list)

#######################################
# importing hallmark geneset database #
#######################################
hallmark <-
  readRDS(url(
    "http://bioinf.wehi.edu.au/MSigDB/v7.1/Hs.h.all.v7.1.entrez.rds"
  ))

######################################################
# Obtaining and processing manifest file annotations #
######################################################
# importing manifest file
manifest <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/infinium-methylationepic-v-1-0-b5-manifest-file.csv")
# modifying manifest file
# extract only the part of this column before the first semicolon
manifest$UCSC_RefGene_Group <- sub(";.*", "", manifest$UCSC_RefGene_Group)
# Replace blank values with "Open Sea"
manifest$Relation_to_UCSC_CpG_Island[manifest$Relation_to_UCSC_CpG_Island == ""] <- "Open Sea"
# Remove "N_" and "S_" prefixes
manifest$Relation_to_UCSC_CpG_Island <- gsub("^[NS]_", "", manifest$Relation_to_UCSC_CpG_Island)
# Create the new column 'promoter_associated'
manifest$Promoter_associated <- ifelse(grepl("Promoter_Associated", manifest$Regulatory_Feature_Group), 1, 0)
# Create the new columns with 0 for blanks and 1 for non-blanks
manifest$Phantom5_associated <- ifelse(manifest$Phantom5_Enhancers == "", 0, 1)
manifest$DNaseHyper_associated <- ifelse(manifest$DNase_Hypersensitivity_Evidence_Count == "", 0, 1)
manifest$OpenChromatin_associated <- ifelse(manifest$OpenChromatin_Evidence_Count == "", 0, 1)
manifest$TFBS_associated <- ifelse(manifest$TFBS_Evidence_Count == "", 0, 1)
# Replace NA values with 0 in the binary indicator columns
manifest$Promoter_associated[is.na(manifest$Promoter_associated)] <- 0
manifest$Phantom5_associated[is.na(manifest$Phantom5_associated)] <- 0
manifest$DNaseHyper_associated[is.na(manifest$DNaseHyper_associated)] <- 0
manifest$OpenChromatin_associated[is.na(manifest$OpenChromatin_associated)] <- 0
manifest$TFBS_associated[is.na(manifest$TFBS_associated)] <- 0

#############################
# Relation UCSC CpG Islands #
#############################
# Create subsets within the manifest file
sig_subset <- manifest %>% filter(Name %in% sig.cpg)
all_subset <- manifest %>% filter(Name %in% all.cpg)

# Add a column to identify the subset
sig_subset$subset <- "CpGs of colocalizing mQTLs"
all_subset$subset <- "All CpGs\nregulated by mQTLs"

# Combine subsets into a single data frame
combined_data <- bind_rows(sig_subset, all_subset)

# Perform chi-square test
chi_table <- combined_data %>%
  count(subset, Relation_to_UCSC_CpG_Island) %>%
  pivot_wider(names_from = subset, values_from = n, values_fill = 0)

chi_test <- chisq.test(chi_table[-1]) # Exclude the first column (Relation_to_UCSC_CpG_Island)
p_value <- chi_test$p.value

# Calculate proportions for Relation_to_UCSC_CpG_Island
plot_data <- combined_data %>%
  group_by(subset, Relation_to_UCSC_CpG_Island) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(subset) %>%
  mutate(proportion = count / sum(count))

# Define output file path
output_path <- "/gpfs/data/pierce-lab/james.li/AllgSens/output/genomic_context/ALL_LOCI_Relation_to_UCSC_CpG_Island.png"

# Create the plot
plot <- ggplot(plot_data, aes(x = subset, y = proportion, fill = Relation_to_UCSC_CpG_Island)) +
  geom_bar(stat = "identity", position = "stack") +
  geom_text(
    aes(label = scales::percent(proportion, accuracy = 0.1)),
    position = position_stack(vjust = 0.5),
    size = 6 # Larger size for proportions
  ) +
  annotate(
    "text",
    x = 1.5, # Centered between the two bars
    y = 1.05, # Just above the top of the plot
    label = paste("Chi-square p-value:", signif(p_value, digits = 3)),
    size = 6,
    hjust = 0.5
  ) +
  labs(
    x = NULL,
    y = "Proportion",
    fill = "Relation to UCSC CpG Island"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 16, hjust = 0.5, vjust = 0.5), # Larger x-axis text
    axis.text.y = element_text(size = 18), # Larger y-axis text
    axis.title.y = element_text(size = 22, face = "bold"), # Emphasized y-axis label
    legend.position = "bottom",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14),
    text = element_text(size = 16) # General text size
  )

# Save the plot as a high-quality PNG
ggsave(output_path, plot = plot, width = 10, height = 10, dpi = 300)

#####################################
# Enrichment of UCSC RefGene Groups #
#####################################

manifest$UCSC_RefGene_Group <- gsub("'","",manifest$UCSC_RefGene_Group)
manifest <- manifest %>% mutate(UCSC_RefGene_Group=ifelse(UCSC_RefGene_Group=="3UTR","UTR3",UCSC_RefGene_Group))
manifest <- manifest %>% mutate(UCSC_RefGene_Group=ifelse(UCSC_RefGene_Group=="5UTR","UTR5",UCSC_RefGene_Group))

# Define the categories of interest in UCSC_RefGene_Group
categories_of_interest <- c("1stExon", "UTR3", "UTR5", "Body", "ExonBnd", "TSS1500", "TSS200")

# Create subsets
sig_subset <- manifest %>% filter(Name %in% sig.cpg)
all_subset <- manifest %>% filter(Name %in% all.cpg)

# Add a column to identify the subset
sig_subset$subset <- "sig.cpg"
all_subset$subset <- "all.cpg"

# Combine subsets into a single data frame
combined_data <- bind_rows(sig_subset, all_subset)

# Create binary indicator variables for each category in categories_of_interest
for (category in categories_of_interest) {
  combined_data[[paste0("is_", category)]] <- ifelse(combined_data$UCSC_RefGene_Group == category, 1, 0)
}

# Perform logistic regression for each binary indicator variable
odds_ratios <- categories_of_interest %>%
  lapply(function(category) {
    model <- glm(as.formula(paste0("is_", category, "~ subset")), data = combined_data, family = binomial)
    tidy(model) %>%
      filter(term == paste0("subsetsig.cpg")) %>%
      mutate(odds_ratio = exp(estimate), p_value = p.value, category = category)
  }) %>%
  bind_rows()

# rename UTR names
odds_ratios <- odds_ratios %>% 
  mutate(category=ifelse(category=="UTR3","3' UTR",category)) %>% 
  mutate(category=ifelse(category=="UTR5","5' UTR",category))

# Define output file path
output_path <- "/gpfs/data/pierce-lab/james.li/AllgSens/output/genomic_context/ALL_LOCI_UCSC_RefGene_Group_OR.png"

# Create the plot
plot <- ggplot(odds_ratios, aes(x = category, y = odds_ratio, ymin = exp(estimate - 1.96*std.error), ymax = exp(estimate + 1.96*std.error))) +
  geom_pointrange(size = 1.2, color = "blue") + 
  geom_errorbar(width = 0.2) +
  # Add p-value labels slightly to the right of each error bar center
  geom_text(
    aes(label = paste("p =", signif(p_value, digits = 3))),
    position = position_nudge(x = 0.2), # Nudge the p-value labels to the right
    size = 6, 
    hjust = 0, # Align text to the left so it appears to the right of the error bar
    vjust = 0.5 # Vertically align text with the error bar
  ) +
  # Add a red dashed line at y = 1
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", size = 1) +
  labs(
    x = "Relation to Nearby Genes",
    y = "Odds Ratio"
    # Removed the title argument to remove the chart title
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 16, hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(size = 18),
    axis.title.y = element_text(size = 22, face = "bold"),
    axis.title.x = element_text(size = 22, face = "bold"),
    legend.position = "none",
    text = element_text(size = 16),
    plot.margin = margin(5, 40, 5, 5)  # Increased right margin to 100 for more space
  ) +
  coord_cartesian(clip = "off")  # Allow content outside the plot area

# Save the plot as a high-quality PNG with a wider plot
ggsave(output_path, plot = plot, width = 12, height = 5, dpi = 300)  # Increased width of the plot


##################################
# Enrichment of genomic elements #
##################################

# Create subsets
sig_subset <- manifest %>% filter(Name %in% sig.cpg)
all_subset <- manifest %>% filter(Name %in% all.cpg)

# Combine subsets into a single data frame and create a binary variable for each unique UCSC_RefGene_Group
combined_data <- bind_rows(sig_subset, all_subset) %>%
  mutate(UCSC_RefGene_Group_binary = ifelse(UCSC_RefGene_Group != "", 1, 0)) %>%
  mutate(subset = ifelse(Name %in% sig.cpg, "CpGs of colocalizing mQTLs", "All CpGs\nregulated by mQTLs"))

# Define the binary indicator columns
indicator_columns <- c("Phantom5_associated", "DNaseHyper_associated", "OpenChromatin_associated", "TFBS_associated")

# Calculate odds ratios and p-values for each binary indicator variable
odds_ratio_data <- lapply(indicator_columns, function(col_name) {
  # Perform logistic regression for each binary indicator variable
  model <- glm(as.formula(paste(col_name, "~ subset")), data = combined_data, family = binomial)
  
  # Extract the odds ratio and p-value from the model
  model_summary <- tidy(model) %>%
    filter(grepl("subset",term)) %>%
    mutate(
      odds_ratio = exp(estimate),
      p_value = p.value,
      indicator_variable = col_name
    )
  
  # Return the results
  return(model_summary)
}) %>%
  bind_rows()

# Calculate the confidence intervals (log scale) for each odds ratio
odds_ratio_data <- odds_ratio_data %>%
  mutate(
    conf_int_lower = exp(estimate - 1.96 * std.error),
    conf_int_upper = exp(estimate + 1.96 * std.error),
    OR_label = paste0("OR = ", round(odds_ratio, 2))
  )

# Replace the indicator variable names with more readable labels
odds_ratio_data$indicator_variable <- factor(odds_ratio_data$indicator_variable, 
                                             levels = indicator_columns, 
                                             labels = c("Enhancer", "DHS", "Open Chromatin", "TFBS"))

# Define output file path
output_path <- "/gpfs/data/pierce-lab/james.li/AllgSens/output/genomic_context/ALL_LOCI_GenomicElement_OR.png"

# Create the plot
plot <- ggplot(odds_ratio_data, aes(x = indicator_variable, y = odds_ratio, ymin = conf_int_lower, ymax = conf_int_upper)) +
  geom_pointrange(size = 1.2, color = "blue") + 
  geom_errorbar(width = 0.2) +
  # Add p-value labels slightly to the right of each error bar center
  geom_text(
    aes(label = paste("p =", signif(p_value, digits = 3))),
    position = position_nudge(x = 0.2), # Nudge the p-value labels to the right
    size = 6, 
    hjust = 0, # Align text to the left so it appears to the right of the error bar
    vjust = 0.5 # Vertically align text with the error bar
  ) +
  # Add a red dashed line at y = 1
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", size = 1) +
  labs(
    x = "Regulatory Element",
    y = "Odds Ratio"
    # Removed the title argument to remove the chart title
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 16, hjust = 0.5, vjust = 0.5),
    axis.text.y = element_text(size = 18),
    axis.title.y = element_text(size = 22, face = "bold"),
    axis.title.x = element_text(size = 22, face = "bold"),
    legend.position = "none",
    text = element_text(size = 16),
    plot.margin = margin(5, 100, 5, 5)  # Increased right margin to 100 for more space
  ) +
  coord_cartesian(clip = "off")  # Allow content outside the plot area

# Save the plot as a high-quality PNG with a wider plot
ggsave(output_path, plot = plot, width = 12, height = 5, dpi = 300)  # Increased width of the plot

################################
# Gene set enrichment analysis #
################################
# loading packages
library(missMethyl)
library(data.table)
library(dplyr)
library(ggplot2)
library(dplyr)

GSEA_GO <-
  data.frame(gometh(
    sig.cpg,
    all.cpg,
    collection = ("GO"),
    array.type = c("EPIC")
  ))
GSEA_KEGG <-
  data.frame(gometh(
    sig.cpg,
    all.cpg,
    collection = ("KEGG"),
    array.type = c("EPIC")
  ))
GSEA_HALLMARK <-
  gsameth(sig.cpg,
          all.cpg,
          collection = hallmark,
          array.type = c("EPIC"))
GSEA_HALLMARK <- data.frame(GSEA_HALLMARK) 
GSEA_HALLMARK$Description <- rownames(GSEA_HALLMARK)

COMBINED_GSEA_DF <- rbind(
  GSEA_GO %>% dplyr::filter(P.DE < 0.05) %>% dplyr::rename(Description=TERM) %>% dplyr::mutate(GSEA="GO") %>% dplyr::select(GSEA, Description, N, DE, P.DE, FDR),
  GSEA_KEGG %>% dplyr::filter(P.DE < 0.05) %>% dplyr::mutate(GSEA="KEGG") %>% dplyr::select(GSEA, Description, N, DE, P.DE, FDR),
  GSEA_HALLMARK %>% dplyr::filter(P.DE < 0.05) %>% dplyr::mutate(GSEA="HALLMARK") %>% dplyr::select(GSEA, Description, N, DE, P.DE, FDR)
) %>% mutate(GSEA = factor(GSEA, levels = c("HALLMARK", "KEGG", "GO"))) %>% dplyr::arrange(GSEA,P.DE)
write.table(COMBINED_GSEA_DF,file=paste0("/gpfs/data/pierce-lab/james.li/AllgSens/output/GSEA/ALL_LOCI_GSEA.tsv"),quote=F,row.names=F,col.names=T,sep="\t")
