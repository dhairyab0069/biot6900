# Portfolio 3: Clinical AI application (breast cancer)

*Name:* Dhairya Bhatia

*Status:* analysis done, report not written yet.

*Clinical question:* which breast cancer patients die within 5 years of diagnosis, and can a model's prediction be trusted?

Every part uses breast cancer. Labs 9 and 10 were first done on other diseases (a synthetic HIV cohort, colon tissue images), so those methods are redone here on breast cancer data. Lab 11 ran on its synthetic stand-in, so it is rerun here on real TCGA-BRCA data. No synthetic data is used in this folder.

## Data (all public, none committed)

| Part | Data | Source |
|---|---|---|
| 1, 3 | Pathology report text, 9,523 TCGA reports (OCR) | Kefeli et al. 2024, TCGA-Reports, github.com/tatonetti-lab/tcga-path-reports (MIT) |
| 1, 3, 4 | TCGA-BRCA clinical, survival, RNA-seq, protein (RPPA) | UCSC Xena TCGA-BRCA files, read from `~/challenge-ref/data/tcga-brca/raw/` (set `BRCA_RAW` to change) |
| 2 | BreastMNIST 224 px, 780 breast ultrasound images (from BUSI) | MedMNIST v3, zenodo.org/records/10519652 (CC BY 4.0) |

Put `TCGA_Reports.csv` and `breastmnist_224.npz` in `data/` (git ignores it).

## How to run

```
conda activate biot6900
pip install lifelines          # the rest is already in the env (torch, sklearn, monai)
cd notebooks && jupyter nbconvert --to notebook --execute --inplace 01_nlp.ipynb   # and 02, 03, 04
```

The notebooks are built from `src/*.py` with `python make_nb.py src/01_nlp.py notebooks/01_nlp.ipynb`. Shared loaders are in `common.py`. Numbers go to `results/*.json`, figures to `figures/`.

## Results (numbers only; interpretation goes in the report)

*Label:* died within 5 years = 1, followed for more than 5 years = 0. Patients censored before 5 years are left out of Parts 1 and 3 (352 of 1,097 have a label). Part 4 uses all patients.

| Part | Setup | Result |
|---|---|---|
| 1 NLP | 345 reports, 96 deaths, 5-fold CV x 10 | Rule features AUROC 0.60; TF-IDF text 0.76; later-event words removed 0.76 (only 5 reports use them); site code alone 0.70; text on unseen hospitals 0.50; rule features on unseen hospitals 0.56 |
| 2 Imaging | ResNet-18 (ImageNet), fine-tuned; 546 / 78 / 156 images | Test AUROC 0.925 (95% CI 0.86 to 0.97), sensitivity 0.86, specificity 0.89; centre only 0.91, border only 0.82; mean Grad-CAM share in the centre box 0.54 (box is 36% of the image) |
| 3 Multimodal | 334 patients, 92 deaths, logistic regression, 5-fold CV x 10 | Clinical 0.76, RNA 0.67, text 0.79, late fusion (all 3) 0.83, early fusion (all 3) 0.80, early fusion (clinical + RNA) 0.74. Unseen hospitals: clinical 0.77, text 0.58, late fusion 0.76. Protein set (256 patients): late fusion 0.75 |
| 4 Survival | 1,083 patients, 151 deaths, median follow-up 2.4 years | 5-year survival by stage I to IV: 0.91, 0.86, 0.73, 0.27 (log-rank p = 6.5e-20). Cox C-index clinical 0.761, clinical + RNA 0.765. Out-of-fold high vs low risk: HR 3.14, 5-year survival 0.71 vs 0.92. Trial for HR 0.7: 247 events, about 846 high-risk patients |

## Figures

1. `fig1_nlp.png`: ROC curves and the leakage and hospital checks
2. `fig2_imaging.png`: Grad-CAM examples, test ROC with the shortcut test, where the model looks
3. `fig3_multimodal.png`: AUROC per data type and fusion, random folds vs unseen hospitals; subtypes
4. `fig4_survival.png`: Kaplan-Meier by stage and by risk group; trial size

## Notes and limits

- Grad-CAM is written out by hand: MONAI's `GradCAM` (used in Lab 10) gave the inverted map in a check (correlation -1.00 with the hand-written version).
- The ultrasound images are different patients from TCGA, so Part 2 is not joined to survival.
- No slide-image branch in Part 3: real slide features for these patients are not available here.
- The enrolment simulation in Part 4 uses assumed numbers (30 sites, about 1 patient per site per month), not data.
- TCGA has no randomised treatment arms, so every marker here is prognostic, not predictive.
- AI use: code written with Claude Code (Anthropic); analysis choices and all interpretation are mine.
