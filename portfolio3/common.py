"""Shared loaders for Portfolio 3 (breast cancer, TCGA-BRCA). Real public data only.

Data:
  - TCGA-BRCA release files (UCSC Xena) in ~/challenge-ref/data/tcga-brca/raw/ (set BRCA_RAW to change)
  - TCGA pathology report text: Kefeli et al. 2024, TCGA-Reports (MIT), data/TCGA_Reports.csv
  - BreastMNIST 224 px (MedMNIST v3, CC BY 4.0), data/breastmnist_224.npz
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.environ.get("BRCA_RAW", os.path.expanduser("~/challenge-ref/data/tcga-brca/raw"))
FIVE_YEARS = 1826  # days
SEED = 0


def survival():
    """One row per patient (primary tumour sample only): OS event, OS time in days."""
    s = pd.read_csv(os.path.join(RAW, "survival.tsv"), sep="\t")
    s = s[s["sample"].str.endswith("-01")].dropna(subset=["OS", "OS.time"])
    s = s.drop_duplicates("_PATIENT").set_index("_PATIENT")
    return s[["OS", "OS.time"]].rename(columns={"OS": "event", "OS.time": "time"})


def five_year_label(s):
    """1 = died within 5 years, 0 = followed past 5 years. Patients censored before 5 years
    are left out, because their 5-year status is unknown."""
    dead5 = (s["event"] == 1) & (s["time"] <= FIVE_YEARS)
    alive5 = s["time"] > FIVE_YEARS
    y = pd.Series(np.nan, index=s.index)
    y[dead5] = 1
    y[alive5] = 0
    return y.dropna().astype(int).rename("dead5")


STAGE_NUM = {"I": 1, "II": 2, "III": 3, "IV": 4}


def clinical():
    """Clinical table at diagnosis: age, stage (1-4), positive lymph nodes, ER, PR, HER2, PAM50."""
    c = pd.read_csv(os.path.join(RAW, "clinical.tsv"), sep="\t", dtype=str)
    c = c[c["sampleID"].str.endswith("-01")].copy()
    c["patient"] = c["sampleID"].str[:12]
    c = c.drop_duplicates("patient").set_index("patient")
    out = pd.DataFrame(index=c.index)
    out["age"] = pd.to_numeric(c["age_at_initial_pathologic_diagnosis"], errors="coerce")
    st = c["pathologic_stage"].str.extract(r"Stage (IV|I{1,3})")[0]
    out["stage"] = st.map(STAGE_NUM)
    out["nodes_pos"] = pd.to_numeric(c["number_of_lymphnodes_positive_by_he"], errors="coerce")
    out["er_pos"] = c["breast_carcinoma_estrogen_receptor_status"].map({"Positive": 1, "Negative": 0})
    out["pr_pos"] = c["breast_carcinoma_progesterone_receptor_status"].map({"Positive": 1, "Negative": 0})
    out["her2_pos"] = c["lab_proc_her2_neu_immunohistochemistry_receptor_status"].map({"Positive": 1, "Negative": 0, "Equivocal": 0.5})
    out["pam50"] = c["PAM50Call_RNAseq"]
    out["site"] = c.index.str[5:7]  # tissue source site code from the barcode
    return out


def omics(name):
    """Patients x features for rna_hiseq, protein_rppa or copy_number_gistic (primary tumour samples)."""
    df = pd.read_csv(os.path.join(RAW, name + ".tsv.gz"), sep="\t", index_col=0)
    df = df.loc[:, df.columns.str.endswith("-01")].T
    df.index = df.index.str[:12]
    df = df[~df.index.duplicated()]
    return df.apply(pd.to_numeric, errors="coerce")


def reports():
    """Pathology report text, one row per patient (several reports for one patient are joined)."""
    r = pd.read_csv(os.path.join(HERE, "data", "TCGA_Reports.csv"))
    r["patient"] = r["patient_filename"].str[:12]
    return r.groupby("patient")["text"].apply(lambda t: "\n".join(t))
