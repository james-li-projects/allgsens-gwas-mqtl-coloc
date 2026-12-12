library(dplyr)
library(data.table)

##################################################
# calculating effective sample sizes utilized in GWAS populations 
# EUR
Nc <- 20492
Nu <- 23342
Neff_EUR <- 4 * Nc * Nu / (Nc + Nu)
# EAS
Nc <- 8246
Nu <- 16786
Neff_EAS <- 4 * Nc * Nu / (Nc + Nu)
# Cross-ancestry
Nc <- 20492 + 8246
Nu <- 23342 + 16786
Neff_XANCESTRY <- 4 * Nc * Nu / (Nc + Nu)

##################################################
# importing allele frequencies and harmonizing the effect alleles
EUR_afreq <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/1kg/EUR/EUR.afreq")
EAS_afreq <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/1kg/EAS/EAS.afreq")
## setting the A1 as the smaller allele
### EUR
setDT(EUR_afreq)
EUR_afreq[, `:=`(
  A1      = fifelse(ALT < REF, ALT, REF),
  A2      = fifelse(ALT < REF, REF, ALT),
  A1_FREQ = fifelse(ALT < REF, ALT_FREQS, 1 - ALT_FREQS)
)]
EUR_afreq[, ID_hg19 := paste(`#CHROM`, POS, A2, A1, sep=":")]
### EAS
setDT(EAS_afreq)
EAS_afreq[, `:=`(
  A1      = fifelse(ALT < REF, ALT, REF),
  A2      = fifelse(ALT < REF, REF, ALT),
  A1_FREQ = fifelse(ALT < REF, ALT_FREQS, 1 - ALT_FREQS)
)]
EAS_afreq[, ID_hg19 := paste(`#CHROM`, POS, A2, A1, sep=":")]
## joining allele frequencies and creating an ancestry-weighted allele frequency column
JOINED_FREQ <- EUR_afreq[, .(ID_hg19, A1_FREQ_EUR = A1_FREQ)][
  EAS_afreq[, .(ID_hg19, A1_FREQ_EAS = A1_FREQ)],
  on = "ID_hg19",
  nomatch = 0
]
JOINED_FREQ[, A1_FREQ_XANCESTRY :=
              (A1_FREQ_EUR * Neff_EUR + A1_FREQ_EAS * Neff_EAS) / (Neff_EUR + Neff_EAS)
]

##################################################
# importing summary statistics and harmonizing alleles
sumstats <- fread("/gpfs/data/pierce-lab/james.li/AllgSens/data/hum0551.v1.gwas.v1/Sensitization_CrossAncestries.txt") %>% mutate(
  Allele1=toupper(Allele1),
  Allele2=toupper(Allele2)
)

# harmonizing A1 alleles
setDT(sumstats)
sumstats[, `:=`(
  A1   = fifelse(Allele1 < Allele2, Allele1, Allele2),
  A2   = fifelse(Allele1 < Allele2, Allele2, Allele1),
  beta = fifelse(Allele1 < Allele2, Effect, -Effect)
)]
sumstats[, ID_hg19 := paste(Chromosome, Position, A2, A1, sep=":")]

##################################################
# load in rsID/liftOver variant dictionary and join with allele frequencies
SNP_GRCh37_38_match_update <- readRDS("/gpfs/data/pierce-lab/rsID_dictionary/SNP_GRCh37_38_match_update.rds")
# harmonizing the variant dictionary to have a consistent variant ID as for the GWAS
info <- SNP_GRCh37_38_match_update
setDT(info)
info[, `:=`(
  A1 = fifelse(allele1_37 < allele2_37, allele1_37, allele2_37),
  A2 = fifelse(allele1_37 < allele2_37, allele2_37, allele1_37)
)]
info[, ID_hg19 := paste(chr, pos37, A2, A1, sep=":")]
# restricting this variant dictionary only to records in the GWAS sumstats
info <- info %>% filter(ID_hg19 %in% sumstats$ID_hg19)
# creating an hg38 variant ID
setDT(info)
info[, ID_hg38 := paste(chr, pos38, A2, A1, sep=":")]
info <- info %>% mutate(variant_id=ID_hg38) %>% select(variant_id,ID_hg19)
# joining allele frequencies to info
df1 <- info
df2 <- JOINED_FREQ %>% mutate(GWAS_MAF = ifelse(A1_FREQ_XANCESTRY > 0.5,1-A1_FREQ_XANCESTRY,A1_FREQ_XANCESTRY)) %>% select(ID_hg19,GWAS_MAF)
annotated_af_info <- inner_join(df1,df2,by=c("ID_hg19"))
setDT(annotated_af_info)
annotated_af_info[, c("chr_hg38", "pos_hg38", "A2", "A1") :=
                    tstrsplit(variant_id, ":", fixed = TRUE)]
annotated_af_info[, pos_hg38 := as.integer(pos_hg38)]

##################################################
# extracting GWAS lead variants using a 1e-6 threshold among variants existing in mQTL datasets and also using hg19 coordinates
library(topr)
variants_GTEx <- fread("/gpfs/data/pierce-lab/james.li/imQTL/data/GTEx/genetic_data/processed_genetic_data_chrprefix.pvar")$ID
filtered_info <- info %>% mutate(variant_id=paste0("chr",variant_id)) %>% filter(variant_id %in% variants_GTEx)
parsed_sumstats <- sumstats %>% inner_join(filtered_info, by = "ID_hg19") %>% mutate(CHROM=paste0("chr",Chromosome)) %>% rename(POS=Position,ID=variant_id,P=`P-value`) %>% select(CHROM, POS, ID, ID_hg19, MarkerName, A1, A2, beta, P)
lead_variant_df <- get_lead_snps(parsed_sumstats,thresh = 1e-06,region_size = 4e+06)
# converting lead variant coordinates to hg38 based on the ID column 
lead_variant_df$CHROM <- sub(":.*", "", lead_variant_df$ID)
lead_variant_df$POS   <- as.integer(sub("^[^:]+:([^:]+):.*", "\\1", lead_variant_df$ID))
# writing out lead variant df
write.table(
  lead_variant_df,
  file = "/gpfs/data/pierce-lab/james.li/AllgSens/input/leadvariants.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)
# writing out smaller lead variant tables to paralellize
k <- 7
out_dir <- "/gpfs/data/pierce-lab/james.li/AllgSens/input/lead_variant_parts"
n <- nrow(lead_variant_df)
grp <- rep(seq_len(k), length.out = n)
for (i in seq_len(k))
  write.table(
    lead_variant_df[grp == i, ],
    file = paste0(out_dir, "/leadvariants_part_", i, ".tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

##################################################
# preparing GWAS coloc inputs
## obtaining annotated lead variants
annotated_lead_variant_df <- annotated_af_info %>% filter(ID_hg19 %in% lead_variant_df$ID_hg19) %>% mutate(variant_id=paste0("chr",variant_id))

## annotating hg38 coordinates for sumstats and filtering for those within QTL files
variants_GTEx <- fread("/gpfs/data/pierce-lab/james.li/imQTL/data/GTEx/genetic_data/processed_genetic_data_chrprefix.pvar")$ID
sumstats_annotated_hg38 <- inner_join(sumstats,df1,by=c("ID_hg19"))
setDT(sumstats_annotated_hg38)
sumstats_annotated_hg38[, c("chr_hg38", "pos_hg38", "A2_hg38", "A1_hg38") :=
                          tstrsplit(variant_id, ":", fixed = TRUE)]
sumstats_annotated_hg38[, pos_hg38 := as.integer(pos_hg38)]
sumstats_annotated_hg38 <- sumstats_annotated_hg38 %>% mutate(variant_id=paste0("chr",variant_id)) %>% filter(variant_id %in% variants_GTEx)
sumstats_annotated_hg38 <- inner_join(sumstats_annotated_hg38,df2,by=c("ID_hg19"))

##################################################
# extracting GWAS coloc windows for each lead variant
out_dir <- "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_gwas_windows"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

WINDOW <- 250000L

# helper: safe filename token
safe_variant_id <- function(x) {
  # keep it simple + filesystem-safe
  x <- gsub("^chr", "chr", x)                 # no-op, but explicit
  x <- gsub("[:/\\s]+", "_", x)               # ":" -> "_", spaces/slashes -> "_"
  x <- gsub("[^A-Za-z0-9._-]+", "", x)        # drop anything weird
  x
}

# Make sure we're using data.table
if (!is.data.table(sumstats_annotated_hg38)) setDT(sumstats_annotated_hg38)
if (!is.data.table(annotated_lead_variant_df)) setDT(annotated_lead_variant_df)

# (optional but recommended) index for fast lookups
setkey(sumstats_annotated_hg38, variant_id)

lead_variants <- annotated_lead_variant_df[["variant_id"]]

for (v in lead_variants) {
  hit <- sumstats_annotated_hg38[J(v), nomatch = 0L]
  if (nrow(hit) == 0L) {
    message("No match for lead variant_id: ", v, " (skipping)")
    next
  }
  # if there are multiple matching rows, just take the first for the window center
  chr0 <- hit[1, chr_hg38]
  pos0 <- as.integer(hit[1, pos_hg38])
  win <- sumstats_annotated_hg38[
    chr_hg38 == chr0 & pos_hg38 >= (pos0 - WINDOW) & pos_hg38 <= (pos0 + WINDOW)
  ]
  # parsing this window
  win<-win%>%
    mutate(GWAS_beta=beta,GWAS_varbeta=StdErr^2)%>%
    mutate(GWAS_N=round(Neff_XANCESTRY),GWAS_type="cc",trait="AllgSens")%>%
    select(variant_id,GWAS_beta,GWAS_varbeta,GWAS_MAF,GWAS_N,trait,GWAS_type)
  # writing out window as a tsv
  safe_v <- safe_variant_id(v)
  out_path <- file.path(out_dir, paste0(safe_v, ".tsv"))
  fwrite(
    win,
    file = out_path,
    sep = "\t",
    quote = FALSE,
    col.names = TRUE,
    row.names = FALSE
  )
  message("Wrote: ", out_path, " (n=", nrow(win), ")")
}

# writing out annotated sumstats
write.table(sumstats_annotated_hg38,file="/gpfs/data/pierce-lab/james.li/AllgSens/input/sumstats_annotated_hg38.tsv",quote=F,row.names=F,col.names=T,sep="\t")