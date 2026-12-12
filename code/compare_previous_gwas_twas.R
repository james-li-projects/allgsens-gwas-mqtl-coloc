library(data.table)
library(dplyr)

# import cytoband dictionary
cytoband_dictionary <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/ucsc.hg38.cytoband.txt",header=T)
colnames(cytoband_dictionary) <- c("Chr","Start",       "End","Band","Stain")

# import variant and rsid dictionary
SNP_GRCh37_38_match_update <- readRDS("/gpfs/data/pierce-lab/rsID_dictionary/SNP_GRCh37_38_match_update.rds")

# extracting genomic coordinates of previously published GWAS variants based on main text (xancestry), sumstats (xancestry), japanese-specific main text, and gwas catalog
## main text
previous_gwas_rsid <- c(
  "rs859624", "rs891058", "rs4672450", "rs13383830", "rs12999970",
  "rs3769684", "rs12634152", "rs55896948", "rs6881270", "rs12515523",
  "rs1438673", "rs1140310", "rs4410871", "rs76998125", "rs1444787",
  "rs715440", "rs7126721", "rs7126418", "rs3024971", "rs10519067",
  "rs2234898", "rs5760364", "rs9607398"
)
## sumstats
previous_gwas_rsid_2 <- (fread("/gpfs/data/pierce-lab/james.li/AllgSens/input/leadvariants.tsv") %>% filter(P<5e-8))$MarkerName 
## japanese-specific variants
previous_gwas_rsid_3 <- c("rs13398375", "rs4672450", "rs13383830", "rs4673259", "rs6444284", "rs11746643", "rs6594499", "rs6886615", "rs9272002", "rs9483788", "rs76015065", "rs1612986", "rs7087984", "rs61566046", "rs3122929", "rs1557685", "rs4885062", "rs5760364")
## gwas catalog - previous studies - chr14:107094943 is not a queriable SNP and does not exist on hg38 so it is removed from our analysis
previous_gwas_rsid_4 <- (fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/gwas-association-downloaded_2026-02-20-EFO_0005298.tsv") %>% filter(`P-VALUE` < 5e-8) %>% filter(SNPS!="chr14:107094943"))$SNPS
previous_gwas_rsid <- unique(c(previous_gwas_rsid,previous_gwas_rsid_2,previous_gwas_rsid_3,previous_gwas_rsid_4))

## extracting hg38 coordinates
previous_gwas_location_df <- SNP_GRCh37_38_match_update %>% filter(rsid %in% previous_gwas_rsid)
previous_gwas_location_df <- previous_gwas_location_df %>% select(rsid,chr,pos38) %>% rename(pos=pos38)

# annotating previous gwas loci
for (i in 1:nrow(previous_gwas_location_df)) {
  print(paste("Extracting cytoband:",i))
  # parsing chr and pos values for the current variant
  chr_str <- paste0("chr",previous_gwas_location_df$chr[i])
  current_variant_pos <- previous_gwas_location_df$pos[i] 
  # mapping cytoband from UCSC
  band <- tail((cytoband_dictionary %>% filter(Chr == chr_str) %>% filter(Start < current_variant_pos) %>% filter(End > current_variant_pos))$Band,1)
  cytoband <- paste0(previous_gwas_location_df$chr[i],band)
  # storing cytoband in original DF
  previous_gwas_location_df$loci[i] <- cytoband
  print(cytoband)
}

# keeping only the first instance of each loci
setDT(previous_gwas_location_df)
previous_gwas_location_df_unique <-
  previous_gwas_location_df[!duplicated(loci)]
previous_gwas_location_df <- previous_gwas_location_df_unique

#####################################
# importing lead variants that we could analyze in our dataset
our_lead_variant_df <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/input/leadvariants.tsv") %>% mutate(chr=as.numeric(gsub("chr","",CHROM))) %>% rename(pos=POS)

# annotating loci for lead variants analyzed in this study
for (i in 1:nrow(our_lead_variant_df)) {
  print(paste("Extracting cytoband:",i))
  # parsing chr and pos values for the current variant
  chr_str <- paste0("chr",our_lead_variant_df$chr[i])
  current_variant_pos <- our_lead_variant_df$pos[i] 
  # mapping cytoband from UCSC
  band <- tail((cytoband_dictionary %>% filter(Chr == chr_str) %>% filter(Start < current_variant_pos) %>% filter(End > current_variant_pos))$Band,1)
  cytoband <- paste0(our_lead_variant_df$chr[i],band)
  # storing cytoband in original DF
  our_lead_variant_df$loci[i] <- cytoband
  print(cytoband)
}

# identifying loci that we could not analyze in our dataset
setdiff(
  sort(previous_gwas_location_df$loci),
  sort((our_lead_variant_df%>%filter(P<5e-8))$loci)
)
# confirming all of our analyzed loci at p<5e-8 were previously published
setdiff(
  sort((our_lead_variant_df%>%dplyr::filter(P<5e-8))$loci),
  sort(previous_gwas_location_df$loci)
)

################################
# importing coloc results
coloc_results <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv")
candidate_coloc_hits <- coloc_results %>% filter(PP.H4.abf>0.9)

# importing previous variants that colocalized with eQTLs
eqtl_coloc_variants_ic <- 
  c(
  "rs4673259",
  "rs6886615",
  "rs61566046",
  "rs3122929",
  "rs1557685"
)
eqtl_coloc_variants_gtex <- 
  c(
  "rs4672450",
  "rs12999970",
  "rs55896948",
  "rs6881270",
  "rs1438673",
  "rs4410871",
  "rs715440",
  "rs7126721",
  "rs9607398"
)
eqtl_coloc_variants_all <- unique(c(eqtl_coloc_variants_ic,eqtl_coloc_variants_gtex))
previous_eqtl_location_df <- SNP_GRCh37_38_match_update %>% filter(rsid %in% eqtl_coloc_variants_all)
previous_eqtl_location_df <- previous_eqtl_location_df %>% select(rsid,chr,pos38) %>% rename(pos=pos38)

# annotating loci for these eqtl variants
for (i in 1:nrow(previous_eqtl_location_df)) {
  print(paste("Extracting cytoband:",i))
  # parsing chr and pos values for the current variant
  chr_str <- paste0("chr",previous_eqtl_location_df$chr[i])
  current_variant_pos <- previous_eqtl_location_df$pos[i] 
  # mapping cytoband from UCSC
  band <- tail((cytoband_dictionary %>% filter(Chr == chr_str) %>% filter(Start < current_variant_pos) %>% filter(End > current_variant_pos))$Band,1)
  cytoband <- paste0(previous_eqtl_location_df$chr[i],band)
  # storing cytoband in original DF
  previous_eqtl_location_df$loci[i] <- cytoband
  print(cytoband)
}

# assembling ideogram inputs
loci_gwas <- unique(previous_gwas_location_df$loci)
loci_eqtl <- unique(previous_eqtl_location_df$loci)
loci_mqtl <- unique(candidate_coloc_hits$loci)
df_gwas <- previous_gwas_location_df %>% unique() %>% select(loci,chr,pos,rsid) %>% rename(annotation=loci) %>% mutate(phenotype="Prior GWAS loci")
df_eqtl <- previous_eqtl_location_df %>% unique() %>% select(loci,chr,pos,rsid) %>% rename(annotation=loci) %>% mutate(phenotype="Prior eQTL coloc.")
df_mqtl <- candidate_coloc_hits %>% select(loci,chr,pos,rsid) %>% unique() %>% rename(annotation=loci) %>% mutate(phenotype="mQTL coloc. in this study")
ideogram_df_all <- rbind(df_gwas,df_eqtl,df_mqtl)
ideogram_df_all <- ideogram_df_all %>%
  group_by(annotation) %>%
  mutate(pos = first(pos)) %>%
  ungroup() %>% as.data.frame() %>% select(-rsid) %>% rename(chrom=chr) %>% filter(phenotype!="Prior eQTL coloc.")

# writing out ideogram output
write.table(ideogram_df_all, file="/gpfs/data/pierce-lab/james.li/AllgSens/input/ideogram/input.tsv", quote=F, row.names=F, col.names=T, sep="\t")

# identifying GWAS loci without mQTL hits - 23 loci
setdiff(
  sort(previous_gwas_location_df$loci),
  sort(unique(candidate_coloc_hits$loci))
)

# identifying mQTL coloc loci without GWAS hits - 15 loci
setdiff(
  sort(unique(candidate_coloc_hits$loci)),
  sort(previous_gwas_location_df$loci)
)

# identifying GWAS with mQTL hits - 10 loci
intersect(
  sort(unique(candidate_coloc_hits$loci)),
  sort(previous_gwas_location_df$loci)
)
