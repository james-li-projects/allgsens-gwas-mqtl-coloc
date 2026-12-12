library(ggplot2)
library(dplyr)
library(broom)
library(tidyr)
library(data.table)

# import colocalizing pairs that have been annotated
candidate_coloc_hits_annotated <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/output/candidate_coloc_hits_annotated.tsv")

# import previous cpgs
previous_cpgs <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/previous_cpgs_allgsens.tsv")

# finalize list of unique cpgs from each analysis type
current_study_cpg_list <- unique(candidate_coloc_hits_annotated$cpg_id)
previous_studies_cpg_list <- unique(previous_cpgs$CpG)

# identifying overlapping CpGs
overlap_cpgs <- sort(intersect(c(previous_studies_cpg_list), current_study_cpg_list))
overlap_cpgs
length(overlap_cpgs)

# querying overlapping cpgs
annotated_overlap_1 <- candidate_coloc_hits_annotated %>% filter(cpg_id%in%overlap_cpgs)

# identifying the previous studies that overlap with colocalizing CpGs
annotated_overlap_2 <- previous_cpgs %>% filter(CpG%in%overlap_cpgs) %>% rename(cpg_id=CpG)

# joining the two annotated overlap DFs
annotated_overlap <- inner_join(annotated_overlap_1,annotated_overlap_2,by=c("cpg_id"))

# writing out this table
write.table(annotated_overlap %>% select(loci,combination,cpg_id,rsid,variant_id,beta_gwas,gwas_p,beta_mqtl,pval_nominal,`Allergic Sensitization Phenotype`,PMID,`Direction of association of DNAm`,`P-value`),file="/gpfs/data/pierce-lab/james.li/AllgSens/output/overlap_AllgSens_ewas.tsv",quote=F,row.names=F,col.names=T,sep="\t")

