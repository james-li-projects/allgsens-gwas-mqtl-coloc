library(dplyr)
library(data.table)
#############################
# importing eQTMs
directory <- "/gpfs/data/phs/groups/Projects/GTEx/eQTMs_Oliva_et_al_2023"
file_pattern <- "\\.cor\\.stats\\.complete\\.txt$"
file_list <- list.files(path = directory, pattern = file_pattern, full.names = TRUE)
eQTM <- rbindlist(lapply(file_list, fread), use.names = TRUE, fill = TRUE)
eQTM <- eQTM %>% dplyr::rename(tissue=Tissue,cpg_id=cpg) %>% filter(pvalue < 0.05)

# eqtm sample size df
eqtm_N <- data.frame(tissue=c(
  "ColonTransverse",
  "Lung",                
  "WholeBlood"),
  N=c(
    75,
    131,
    37
  )
)

# filtering coloc results for those with a PP4>0.9
coloc_results <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/all_coloc.tsv")
sig_results <- coloc_results %>% filter(PP.H4.abf>0.9)

# creating a tissue column
sig_results <- sig_results %>%
  mutate(
    tissue = case_when(
      combination == "GTEx_colon" ~ "ColonTransverse",
      combination == "GTEx_lung"  ~ "Lung",
      combination == "GTEx_wb"    ~ "WholeBlood",
      TRUE ~ NA_character_
    )
  )

# compiling results DF with merged eqtm results
sig_results_eqtm <- data.frame(inner_join(sig_results,eQTM,by=c("tissue","cpg_id")) %>% inner_join(eqtm_N,by=c("tissue")) %>% mutate(se_gwas=sqrt(varbeta_gwas),se_mqtl=sqrt(varbeta_mqtl),se_rho=((1-rho^2)/sqrt(N-3))) %>% dplyr::select(tissue,loci,variant_id,cpg_id,gene,beta_gwas,se_gwas,beta_mqtl,se_mqtl,rho,se_rho)) %>% mutate(gene = sub("\\..*$", "", gene))

# annotating gene symbols
library(org.Hs.eg.db)
annots <- data.table(select(org.Hs.eg.db, keys=sig_results_eqtm$gene, columns="SYMBOL", keytype="ENSEMBL")) %>% unique() %>% dplyr::rename(gene=ENSEMBL)
sig_results_eqtm <- inner_join(sig_results_eqtm,annots,by=c("gene"))

# writing output
write.table(sig_results_eqtm,file="/gpfs/data/pierce-lab/james.li/AllgSens/output/eqtm_output.tsv",quote=F,col.names=T,row.names=F,sep="\t")
