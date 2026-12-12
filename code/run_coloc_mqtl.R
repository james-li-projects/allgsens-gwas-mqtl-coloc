#######################
# IMPORTING LIBRARIES #
#######################
library(coloc)
library(dplyr)
library(data.table)
library(tidyr)
library(readxl)

########################################
# IDENTIFYING VARIANTS TO RUN COLOC ON #
########################################
# importing list of lead variants with extracted GWAS data
setwd("/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_gwas_windows/")
lead_variants_hg38_gwas_data <- list.files()
lead_variants_hg38_gwas_data <- unique(gsub(".tsv","",lead_variants_hg38_gwas_data))

# importing list of lead variants with extracted mQTL data
setwd("/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows")
lead_variants_hg38_mqtl_data <- list.files()
lead_variants_hg38_mqtl_data <- unique(variant_id <- sub("^.*_(chr[0-9XY]+_[0-9]+_[ACGT]+_[ACGT]+)\\.tsv$", "\\1", lead_variants_hg38_mqtl_data))

# identifying list of variants with available GWAS and mQTL data after applying p-thresholds of 1e-6 and 1e-5, respectively
lead_variants_hg38_coloc <- intersect(lead_variants_hg38_gwas_data,lead_variants_hg38_mqtl_data)

# initializing df to store coloc results
coloc_results <-data.frame()

###############################
# INITIALIZING LOOP FOR COLOC #
###############################
for (current_lead_variant in lead_variants_hg38_coloc) {
  
  ###########################################
  # IMPORTING GWAS DATA FOR CURRENT VARIANT # 
  ###########################################
  tmp_GWAS <- fread(paste0("/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_gwas_windows/",current_lead_variant,".tsv"))
  tmp_GWAS <- na.omit(tmp_GWAS)
  
  ################################
  # IMPORTING ARGUMENTS FOR MQTL #
  ################################
  # set working directory to imQTL extracted data files
  setwd("/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows/")
  mqtl_file_list <- list.files()[grepl(current_lead_variant,list.files())]
  total_num_mqtl <- length(mqtl_file_list)
  
  # iterating through all imQTLs 
  for (i in 1:length(mqtl_file_list)) {
    
    # printing out evaluated mqtl
    print(paste("Performing coloc on mqtl",i,"out of",total_num_mqtl))
    
    # importing file argument for current imQTL file
    tmp_mqtl_file <- mqtl_file_list[i]
    
    # parsing out relevant strings from imQTL filename
    tmp_cleaned <- sub("\\.tsv$", "", tmp_mqtl_file)
    parts <- strsplit(tmp_cleaned, "_")[[1]]
    tmp_mqtl_combination <- paste(parts[1:2], collapse = "_")
    tmp_mqtl_cpg_id <- parts[3]
    tmp_mqtl_variant_id <- paste(parts[4:7], collapse = ":")
    
    ##################################
    # IMPORTING AND PROCESSING IMQTL #
    ##################################
    # importing mqtl DF
    tmp_mqtl <- fread(paste0("/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows/",tmp_mqtl_file))
    tmp_mqtl <- tmp_mqtl %>%
      mutate(
        sample_size = round(ma_count / (2 * af))
      )
    
    ####################
    # PERFORMING COLOC #
    ####################
    # identifying shared variants between both datasets
    tmp_common_variant_list <- intersect(tmp_GWAS$variant_id,tmp_mqtl$variant_id)
    
    # continue processing for running coloc only if 1) the lead variant is present in both datasets and 2) there are more than 50 variants shared between both datasets
    has_both <- (gsub("_", ":", current_lead_variant) %in% tmp_GWAS$variant_id) & (gsub("_", ":", current_lead_variant) %in% tmp_mqtl$variant_id)
    
    if (length(tmp_common_variant_list) > 50 && has_both) {
      
      # creating coloc datasets
      dataset1 <- tmp_GWAS %>% filter(variant_id %in% tmp_common_variant_list) %>% rename(snp=variant_id) %>% select(snp,GWAS_beta,GWAS_varbeta,GWAS_MAF,GWAS_N,GWAS_type,trait)
      colnames(dataset1) <- gsub("GWAS_","",colnames(dataset1))
      dataset1 <- na.omit(dataset1)
      dataset2 <- tmp_mqtl %>%
        filter(variant_id %in% tmp_common_variant_list) %>%
        mutate(
          snp = variant_id,
          beta = slope,
          varbeta = slope_se^2,
          MAF = ifelse(af>0.5,1-af,af),
          N = sample_size,
          type = "quant"
        ) %>%
        select(snp, beta, varbeta, MAF, N, type)
      dataset2 <- na.omit(dataset2)
      
      # Convert dataset1 to list
      coloc_dataset1 <- list(
        snp     = dataset1$snp,
        beta    = dataset1$beta,
        varbeta = dataset1$varbeta,
        MAF     = dataset1$MAF,
        N       = median(unique(dataset1$N)),  # Ensure it's a single number
        type    = unique(dataset1$type)  # Should be "quant"
      )
      
      # Convert dataset2 to list
      coloc_dataset2 <- list(
        snp     = dataset2$snp,
        beta    = dataset2$beta,
        varbeta = dataset2$varbeta,
        MAF     = dataset2$MAF,
        N       = median(unique(dataset2$N)),
        type    = unique(dataset2$type)
      )
      
      # running coloc and extracting PP.H4
      coloc_output <- coloc.abf(
        coloc_dataset1,
        coloc_dataset2
      )
      PP.H0.abf=coloc_output$summary["PP.H0.abf"]
      PP.H1.abf=coloc_output$summary["PP.H1.abf"]
      PP.H2.abf=coloc_output$summary["PP.H2.abf"]
      PP.H3.abf=coloc_output$summary["PP.H3.abf"]
      PP.H4.abf=coloc_output$summary["PP.H4.abf"]
      
      # create data.frame with the results
      tmp_coloc_results <- data.frame(
        combination=tmp_mqtl_combination,
        cpg_id=tmp_mqtl_cpg_id,
        variant_id=tmp_mqtl_variant_id,
        trait="AllgSens",
        PP.H0.abf=PP.H0.abf,
        PP.H1.abf=PP.H1.abf,
        PP.H2.abf=PP.H2.abf,
        PP.H3.abf=PP.H3.abf,
        PP.H4.abf=PP.H4.abf
      )
      
      # adding additional annotations
      current_lead_variant_colon <- gsub("_", ":", current_lead_variant)
      additional_tmp_annotations <- inner_join(
        dataset1 %>% filter(snp==current_lead_variant_colon) %>% select(snp,beta,varbeta) %>% rename(beta_gwas=beta,varbeta_gwas=varbeta),
        dataset2 %>% filter(snp==current_lead_variant_colon) %>% select(snp,beta,varbeta) %>% rename(beta_mqtl=beta,varbeta_mqtl=varbeta),
        by=c("snp")
      ) %>% 
        rename(variant_id=snp)
      tmp_coloc_results <- inner_join(tmp_coloc_results,additional_tmp_annotations,by=c("variant_id"))
      
      # storing results
      coloc_results <- rbind(
        coloc_results,
        tmp_coloc_results
      ) 
    }
  }
}

############################
# ANNOTATING GWAS P-VALUES #
############################
# importing GWAS p-values
sumstats_annotated_hg38<-fread("/gpfs/data/pierce-lab/james.li/AllgSens/input/sumstats_annotated_hg38.tsv") %>% rename(rsid=MarkerName,gwas_p=`P-value`) %>% select(variant_id,rsid,gwas_p)
# joining with coloc results
coloc_results <- inner_join(coloc_results,sumstats_annotated_hg38,by=c("variant_id"))

###################
# Annotating loci #
###################
# import cytoband dictionary
cytoband_dictionary <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/ucsc.hg38.cytoband.txt",header=T)
colnames(cytoband_dictionary) <- c("Chr","Start",       "End","Band","Stain")

# annotating loci
coloc_results <- coloc_results %>% separate(variant_id,into=c("chr","pos","a2","a1"),remove=F,sep="\\:") %>% mutate(chr=as.integer(gsub("chr","",chr))) %>% filter(chr %in% c(1:22)) %>% mutate(chr=as.numeric(chr))

for (i in 1:nrow(coloc_results)) {
  print(paste("Extracting cytoband:",i))
  # parsing chr and pos values for the current variant
  chr_str <- paste0("chr",coloc_results$chr[i])
  current_variant_pos <- coloc_results$pos[i] 
  # mapping cytoband from UCSC
  band <- tail((cytoband_dictionary %>% filter(Chr == chr_str) %>% filter(Start < current_variant_pos) %>% filter(End > current_variant_pos))$Band,1)
  cytoband <- paste0(coloc_results$chr[i],band)
  # storing cytoband in original DF
  coloc_results$loci[i] <- cytoband
  
  print(cytoband)
}

# adding cytobands to missing records using UCSC queries
coloc_results <- coloc_results %>%
  mutate(
    loci = case_when(
      variant_id == "chr13:99326313:G:A" ~ "13q32.3",
      variant_id == "chr14:98899662:T:C" ~ "14q32.2",
      variant_id == "chr9:99827463:T:C"  ~ "9q31.1",
      TRUE ~ loci   # keep existing loci for all others
    )
  )

############################
# OUTPUTTING COLOC RESULTS #
############################
# writing out coloc results as a tsv
write.table(coloc_results,file=paste0("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv"),quote=F,row.names=F,col.names=T,sep="\t")

# writing out colocalizing pairs with a PP4>0.9
candidate_coloc_hits <- coloc_results %>% filter(PP.H4.abf>0.9)
write.table(candidate_coloc_hits,file="/gpfs/data/pierce-lab/james.li/AllgSens/output/candidate_coloc_hits.tsv",quote=F,row.names=F,col.names=T,sep="\t")

# annotating genes in this colocalizing pair table
library(data.table)
manifest<-fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/infinium-methylationepic-v-1-0-b5-manifest-file.csv")
manifest_subset <- manifest[, .(
  Name,
  UCSC_RefGene_First = tstrsplit(UCSC_RefGene_Name, ";", fixed = TRUE)[[1]],
  CHR_hg38,Start_hg38,End_hg38
)]
manifest_subset <- manifest_subset %>%
  mutate(
    UCSC_RefGene_First = ifelse(
      is.na(UCSC_RefGene_First),
      "",
      UCSC_RefGene_First))
manifest_subset <- manifest_subset %>% rename(cpg_id=Name,cpg_chr_hg38=CHR_hg38) %>% mutate(cpg_pos_hg38 = (Start_hg38+End_hg38)/2) %>% select(-Start_hg38,-End_hg38) 
candidate_coloc_hits_annotated <- inner_join(candidate_coloc_hits,manifest_subset,by=c("cpg_id"))
# annotating mqtl p-values
library(data.table)
mqtl_dir <- "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows"
setDT(candidate_coloc_hits_annotated)
candidate_coloc_hits_annotated[, pval_nominal := NA_real_]
for (i in seq_len(nrow(candidate_coloc_hits_annotated))) {
  comb <- candidate_coloc_hits_annotated[i, combination]
  cpg  <- candidate_coloc_hits_annotated[i, cpg_id]          # will match phenotype_id in file
  vid  <- candidate_coloc_hits_annotated[i, variant_id]      # colon-delimited, matches file variant_id
  vid_u <- gsub(":", "_", vid, fixed = TRUE)
  f <- file.path(mqtl_dir, paste0(comb, "_", cpg, "_", vid_u, ".tsv"))
  if (!file.exists(f)) next
  p <- tryCatch({
    dt <- fread(f, showProgress = FALSE)
    val <- dt[phenotype_id == cpg & variant_id == vid, pval_nominal]
    if (length(val) == 0) NA_real_ else val[1]   # or min(val) if you want
  }, error = function(e) NA_real_)
  candidate_coloc_hits_annotated[i, pval_nominal := p]
}
write.table(candidate_coloc_hits_annotated %>% arrange(chr,pos),file="/gpfs/data/pierce-lab/james.li/AllgSens/output/candidate_coloc_hits_annotated.tsv",quote=F,row.names=F,col.names=T,sep="\t")
