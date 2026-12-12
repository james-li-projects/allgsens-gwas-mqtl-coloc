import os
import re
import glob
from pathlib import Path
import pandas as pd
import sys

# by default displaying all columns
pd.set_option("display.max_columns", None)

# ------------------ inputs ------------------
# old code, now import partition
## leadvariants_tsv = "/gpfs/data/pierce-lab/james.li/AllgSens/input/leadvariants.tsv"
leadvariants_tsv = sys.argv[1]

gtex_dir  = "/gpfs/data/pierce-lab/james.li/imQTL/output/GTEx/mQTL/full_assoc/"

out_dir = "/gpfs/data/pierce-lab/james.li/AllgSens/input/extracted_mqtl_windows"
os.makedirs(out_dir, exist_ok=True)

WINDOW = 250_000
PV_CUTOFF = 1e-5
ALLOWED_TOKENS = ("wb", "colon", "lung")

# ------------------ helpers ------------------
chunk_chr_pat = re.compile(r"(?:\.chunk(\d+))?\.cis_qtl_pairs\.chr(\d+)\.parquet$")

def chrom_to_int(chrom_str: str) -> int:
    return int(re.sub(r"^chr", "", str(chrom_str)))

def get_parsed_combination(parquet_filename: str) -> str:
    stem = Path(parquet_filename).name
    if ".chunk" in stem:
        left = stem.split(".chunk", 1)[0]
    else:
        left = stem.split(".cis_qtl_pairs", 1)[0]
    if "tensorQTL_mQTL_" in left:
        return left.split("tensorQTL_mQTL_", 1)[1]
    return left

def parquet_files_for_chr(parquet_dir: str, chr_num: int) -> list[str]:
    candidates = glob.glob(os.path.join(parquet_dir, "*.parquet"))
    hits = []
    for p in candidates:
        m = chunk_chr_pat.search(Path(p).name)
        if not m:
            continue
        chr_n = int(m.group(2))
        if chr_n == int(chr_num):
            hits.append(p)
    return sorted(hits)

def safe_id(s: str) -> str:
    return str(s).replace(":", "_").replace("/", "_")

# ------------------ load lead variants ------------------
lead = pd.read_csv(leadvariants_tsv, sep="\t", dtype={"#CHROM": str})
lead["POS"] = pd.to_numeric(lead["POS"], errors="coerce")

# ------------------ main loops ------------------
for i, (_, row) in enumerate(lead.iterrows(), start=1):
    print(f"Extracting mQTL windows for lead variant #{i} out of #{len(lead)}")
    chr_num = chrom_to_int(row["CHROM"])
    pos_target = int(row["POS"])
    lead_id = row.get(
        "ID",
        f"chr{chr_num}:{pos_target}:{row.get('REF','')}:{row.get('ALT','')}"
    )
    safe_lead_id = safe_id(lead_id)
    parquet_lists = [
        ("GTEx", parquet_files_for_chr(gtex_dir, chr_num))
    ]
    parquet_lists = [
        (
            cohort,
            [p for p in paths if any(tok in Path(p).name.lower() for tok in ALLOWED_TOKENS)]
        )
        for cohort, paths in parquet_lists
    ]
    for cohort, parquet_paths in parquet_lists:
        for parquet_path in parquet_paths:
            parsed_combination = get_parsed_combination(parquet_path)
            print("Processing tissue: "+parsed_combination)
            pq = pd.read_parquet(parquet_path)
            required_cols = {"variant_id", "phenotype_id", "pval_nominal"}
            missing = required_cols.difference(pq.columns)
            if missing:
                raise KeyError(f"Missing columns {missing} in {parquet_path}")
            vp = pq["variant_id"].astype(str).str.split(":", expand=True)
            if vp.shape[1] < 2:
                raise ValueError(
                    f"variant_id not parseable in {parquet_path}; "
                    f"example={pq['variant_id'].iloc[0]}"
                )
            pq["POS"] = pd.to_numeric(vp[1], errors="coerce")
            window_df = pq[
                (pq["POS"] >= pos_target - WINDOW) &
                (pq["POS"] <= pos_target + WINDOW)
            ].copy()
            if window_df.empty:
                continue
            window_df["pval_nominal"] = pd.to_numeric(window_df["pval_nominal"], errors="coerce")
            lead_variant_id = str(lead_id)
            sig_pheno_ids = (
              window_df.loc[
                (window_df["variant_id"].astype(str) == lead_variant_id) &
                  (window_df["pval_nominal"] < PV_CUTOFF),
                "phenotype_id"
              ]
              .dropna()
              .astype(str)
              .unique()
            )
            if len(sig_pheno_ids) == 0:
              continue
            window_df["_phenotype_id_str"] = window_df["phenotype_id"].astype(str)
            export_df = window_df[window_df["_phenotype_id_str"].isin(sig_pheno_ids)].copy()
            for phenotype_id, ph_df in export_df.groupby("_phenotype_id_str", sort=False):
                safe_pheno = safe_id(phenotype_id)
                ph_df.drop(columns=["_phenotype_id_str"], inplace=True, errors="ignore")
                out_name = f"{cohort}_{parsed_combination}_{safe_pheno}_{safe_lead_id}.tsv"
                out_path = os.path.join(out_dir, out_name)
                ph_df.to_csv(out_path, sep="\t", index=False)
