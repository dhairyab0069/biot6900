# Portfolio 3: Clinical AI application (breast cancer)

*Name:* Dhairya Bhatia

*Status:* analysis and report done. `Portfolio 3 report.docx` is the report (7 pages with references); save it as PDF for Canvas.

*Scope:* the code in this folder is written specifically for breast cancer only (TCGA-BRCA and BreastMNIST). Column names, labels, subtypes (PAM50) and file paths are breast-cancer specific, so it will not run on another disease without changes.

*Clinical question:* which breast cancer patients die within 5 years of diagnosis, and can a model's prediction be trusted?

## Redone assignments

Labs 9 to 12 were first done on other data (a synthetic HIV cohort in Lab 9, colon tissue images in Lab 10, the course's synthetic stand-in in Lab 11). For this portfolio each one is redone on breast cancer data, in `redone assignments/`. No synthetic data is used anywhere in this folder.

| Lab | Redone as | Notebook | Breast cancer data used |
|---|---|---|---|
| 9 Clinical NLP | Part 1: death within 5 years from the pathology report, leakage and hospital checks | `01_nlp.ipynb` | TCGA-BRCA pathology reports + survival |
| 10 Imaging + Grad-CAM | Part 2: benign vs malignant breast ultrasound, Grad-CAM, shortcut test | `02_imaging.ipynb` | BreastMNIST |
| 11 Multimodal fusion | Part 3: clinical + RNA + report text, late vs early fusion, missing data, calibration, subgroups | `03_multimodal.ipynb` | TCGA-BRCA clinical, RNA-seq, protein, reports |
| 12 Stratification + trial design | Part 4: Kaplan-Meier, Cox risk groups, subgroup C-index, trial size | `04_survival.ipynb` | TCGA-BRCA clinical, survival, RNA-seq; ClinicalTrials.gov |
| (schematic) | Figure 0: how the data types are combined | `00_schematic.ipynb` | reads `results/*.json` |

```
portfolio3/
  README.md
  redone assignments/
    common.py          shared loaders (paths, 5-year label, clinical table)
    make_nb.py         builds each notebook from its src/*.py script
    src/               00_schematic.py ... 04_survival.py
    notebooks/         the same code as executed notebooks (outputs saved)
    results/           numbers as JSON, out-of-fold text risk (CSV), ClinicalTrials.gov cache
    figures/           fig0 to fig5
    data/              downloaded inputs, not committed (see below)
```

## Data: every source, what it is, and where it is used

All data is public and de-identified. None of it is committed; the TCGA-BRCA files are read from `~/challenge-ref/data/tcga-brca/raw/` (set `BRCA_RAW` to change) and the other two files go in `redone assignments/data/`.

| File | What it represents | Source | Used in |
|---|---|---|---|
| `clinical.tsv` | TCGA-BRCA clinical record, one row per sample (194 columns). Used: age at diagnosis, pathologic stage (I to IV), positive lymph nodes by H&E, ER, PR and HER2 (IHC) status, PAM50 subtype (from RNA-seq), and the tissue source site code (hospital) from the barcode | UCSC Xena TCGA hub, `TCGA.BRCA.sampleMap/BRCA_clinicalMatrix` (tcga-xena-hub.s3.us-east-1.amazonaws.com) | Parts 1, 3, 4 |
| `survival.tsv` | Curated overall survival: `OS` (1 = died) and `OS.time` (days from diagnosis). Gives the label "died within 5 years" and the survival times | UCSC Xena, `survival/BRCA_survival.txt`, from the TCGA Pan-Cancer Clinical Data Resource (Liu et al., *Cell* 2018) | Parts 1, 3, 4 |
| `rna_hiseq.tsv.gz` | Tumour gene expression, 20,530 genes, Illumina HiSeq, values log2(normalised count + 1) | UCSC Xena, `TCGA.BRCA.sampleMap/HiSeqV2` | Parts 3, 4 |
| `protein_rppa.tsv.gz` | Tumour protein levels from reverse-phase protein arrays (replicate-based normalisation); covers fewer patients | UCSC Xena, `TCGA.BRCA.sampleMap/RPPA_RBN` | Part 3 (separate smaller set) |
| `TCGA_Reports.csv` | OCR text of 9,523 TCGA pathology reports (all cancer types). Only breast cancer patients are used: reports are joined to the TCGA-BRCA survival file by patient barcode, so other cancers drop out | Kefeli et al., TCGA-Reports, *Patterns* 2024; github.com/tatonetti-lab/tcga-path-reports (MIT) | Parts 1, 3 |
| `breastmnist_224.npz` | 780 breast ultrasound images, 224 px, with the official train/val/test split (546/78/156). Label 0 = malignant, 1 = normal or benign; the code flips it so 1 = malignant. Images come from the BUSI dataset (Al-Dhabyani et al., *Data in Brief* 2020) | MedMNIST v3, BreastMNIST, zenodo.org/records/10519652 (CC BY 4.0); Yang et al., *Scientific Data* 2023 | Part 2 |
| ClinicalTrials.gov count | Number of recruiting breast cancer trials (API v2 query, condition "breast cancer", status recruiting): 2,447 on 2026-12-05. Saved in `results/ctgov_cache.json`, used if the site cannot be reached | clinicaltrials.gov/api/v2/studies | Part 4 |

*Checked:* the four TCGA-BRCA files match the SHA-256 checksums in `~/challenge-ref/data/tcga-brca/sources.csv` (retrieved 2026-11-10). The copy number and mutation files in the same folder are not used. Only primary tumour samples (barcode ending `-01`) are used, one per patient.

*Not the same patients:* BreastMNIST images are from a different hospital and different women than TCGA, so Part 2 stands alone and is not part of the fusion.

## How to run

The notebooks were run in VS Code with the `biot6900` conda environment:

1. Open the `portfolio3/redone assignments` folder in VS Code (with the Python and Jupyter extensions).
2. Open a notebook in `notebooks/`, click *Select Kernel* (top right) → *Python Environments* → `biot6900`.
3. Click *Run All*. Run them in order: `01_nlp`, `02_imaging`, `03_multimodal`, `04_survival`, then `00_schematic` (it reads the numbers the others save).

For a `.py` file, pick the interpreter with *Python: Select Interpreter* → `biot6900`, then *Run → Run Without Debugging* (or the ▶ *Run Python File* button).

`lifelines` is the only package not already in the environment (`pip install lifelines` in `biot6900`). The same notebooks also run from a terminal:

```
conda activate biot6900
cd "portfolio3/redone assignments/notebooks"
jupyter nbconvert --to notebook --execute --inplace 01_nlp.ipynb   # and 02, 03, 04, 00
```

The notebooks are built from `src/*.py` with `python make_nb.py src/01_nlp.py notebooks/01_nlp.ipynb`. Numbers go to `results/*.json`, figures to `figures/`. The imaging model trains in about 3 minutes on an Apple GPU (MPS).

## Results (numbers only; interpretation goes in the report)

*Label:* died within 5 years = 1, followed for more than 5 years = 0. Patients censored before 5 years are left out of Parts 1 and 3 (352 of 1,097 have a label). Part 4 uses all patients. All AUROCs are 5-fold cross-validation repeated 10 times (mean ± SD), unless marked test set.

| Part | Setup | Result |
|---|---|---|
| 1 NLP | 345 reports, 96 deaths | Rule features 0.60 ± 0.07; TF-IDF text 0.76 ± 0.06; later-event words removed 0.76 (only 5 reports use them); site code alone 0.70; text on unseen hospitals 0.50; rule features on unseen hospitals 0.56. Top words: see Figure 1C and `results/nlp.json` |
| 2 Imaging | ResNet-18 (ImageNet), fine-tuned; 546 / 78 / 156 images | Test AUROC 0.925 (95% CI 0.86 to 0.97), sensitivity 0.86, specificity 0.89; centre only 0.91, border only 0.82; mean Grad-CAM share in the centre box 0.54 (box is 36% of the image) |
| 3 Multimodal | 334 patients, 92 deaths, logistic regression per data type | Clinical 0.76, RNA 0.67, text 0.79 (best single type), late fusion (all 3) 0.83, early fusion (all 3) 0.80, early fusion (clinical + RNA) 0.74 |
| 3 Missing data | late fusion, one type missing at test time | Clinical missing 0.79, RNA missing 0.84, text missing 0.76 |
| 3 Unseen hospitals | grouped by tissue source site | Clinical 0.77, RNA 0.67, text 0.58, late fusion 0.76, late fusion without text 0.76 |
| 3 Calibration | pooled out-of-fold, late fusion | Brier 0.174 as trained (balanced class weights, mean predicted risk well above the 28% death rate); 0.152 after prior correction to the training death rate |
| 3 Subgroups | late fusion AUROC | Stage I-II 0.76, stage III-IV 0.89; age < 50 0.86, 50-64 0.86, 65+ 0.73; LumA 0.82, LumB 0.86, Basal 0.78, Her2 0.90 (n = 25) |
| 3 Protein | 256 patients, 71 deaths | Protein 0.66; late fusion (clinical + RNA + protein) 0.75 |
| 4 Survival | 1,083 patients, 151 deaths, median follow-up 2.4 years | 5-year survival by stage I to IV: 0.91, 0.86, 0.73, 0.27 (log-rank p = 6.5e-20). Cox C-index clinical 0.761, clinical + RNA 0.765 (1,059 patients, 142 deaths) |
| 4 Risk groups | out-of-fold Cox risk, split at the median | HR 3.14 (log-rank p = 1.6e-11), 5-year survival 0.71 vs 0.92. C-index by subgroup: stage I-II 0.70, III-IV 0.74; age < 50 0.76, 50-64 0.80, 65+ 0.70; LumA 0.72, LumB 0.74, Basal 0.81, Her2 0.73 |
| 4 Trial | high-risk only, HR 0.7, 80% power, alpha 0.05 | 247 events, about 847 high-risk patients; enrolment median 29 months (90th percentile 30) with 30 sites at about 1 patient per site per month (assumed) |

## Figures (for the four required in the report)

| File | In the report | Shows | Required figure it covers |
|---|---|---|---|
| `fig0_schematic.png` | Figure 1 | Data types in, one model per type, late fusion, outputs; imaging shown as a separate cohort; missing-data handling | Multimodal integration schematic |
| `fig5_performance.png` | Figure 4 | Main model: ROC against each single type, calibration before and after prior correction, AUROC by stage, age and PAM50 subtype | Model performance with subgroup breakdown |
| `fig2_imaging.png` | Figure 3 | Grad-CAM overlays (true and false positives and negatives), test ROC with the centre/border shortcut test, where the model looks | Explainability (Grad-CAM) |
| `fig1_nlp.png` | Figure 2 | Text model ROC, leakage and hospital checks, the words that drive the text model | Explainability (feature importance), supporting |
| `fig4_survival.png` | Figure 5 | Kaplan-Meier by stage and by predicted risk group, trial size, risk score C-index by subgroup | Stratification / survival |
| `fig3_multimodal.png` | not used (numbers in Table 2) | AUROC per data type and fusion, random folds vs unseen hospitals; early fusion by subtype | Supporting |

## Notes and limits

- Grad-CAM is written out by hand: MONAI's `GradCAM` (used in Lab 10) gave the inverted map in a check (correlation -1.00 with the hand-written version).
- No slide-image branch in Part 3: real slide features for these patients are not available here, and the ultrasound images are different patients.
- The enrolment simulation in Part 4 uses assumed numbers (30 sites, about 1 patient per site per month), not data.
- TCGA has no randomised treatment arms, so every marker here is prognostic, not predictive.
- The models use class-balanced weights, so raw probabilities overstate risk until corrected (Figure 5B).

## AI use

Claude Code (Anthropic) was used for AI-assisted coding. It wrote the code first, and when something failed it was used to find what was wrong (for example wrong function arguments, syntax errors, or a package that was deprecated or missing) and fix it. It was also used to fix grammar and to check the report against the rubric for anything left out or missing. It also drafted the interpretation paragraphs from my results, which I reviewed and edited. The code was run in VS Code in the `biot6900` conda environment.
