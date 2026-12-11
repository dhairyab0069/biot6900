# %% [markdown]
# # Figure 0: multimodal integration schematic
# Which data types enter the model, how they are fused, and what comes out. Numbers are read from results/*.json,
# so run notebooks 01 to 04 first.

# %%
import json
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

mm = json.load(open("../results/multimodal.json"))
sv = json.load(open("../results/survival.json"))
im = json.load(open("../results/imaging.json"))
rf = mm["random_folds"]

fig, ax = plt.subplots(figsize=(13, 6.2))
ax.set_xlim(0, 13); ax.set_ylim(0, 6.2); ax.axis("off")

def box(x, y, w, h, text, fc, ec="#333333", ls="-", fs=8.5, bold_first=True):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.12", fc=fc, ec=ec, lw=1.2, ls=ls))
    lines = text.split("\n")
    ax.text(x + w / 2, y + h - 0.2, lines[0], ha="center", va="top", fontsize=fs + 0.5, weight="bold" if bold_first else "normal")
    ax.text(x + w / 2, y + h - 0.5, "\n".join(lines[1:]), ha="center", va="top", fontsize=fs, linespacing=1.35)

def arrow(x1, y1, x2, y2, ls="-"):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", lw=1.2, color="#333333", ls=ls))

# inputs
ys = [4.55, 2.95, 1.35]
box(0.1, ys[0], 2.9, 1.3, "Clinical data at diagnosis\nage, stage, positive nodes,\nER, PR, HER2 (6 features)", "#DCE6F2")
box(0.1, ys[1], 2.9, 1.3, "Tumour RNA-seq\n20,530 genes", "#DDEEDD")
box(0.1, ys[2], 2.9, 1.3, "Pathology report text\nOCR of the report written\nat diagnosis (Lab 9 NLP)", "#F8E3D3")
# per-type preprocessing + model
prep = ["median impute, scale\n→ logistic regression", "2,000 most variable genes\n→ 30 PCs → logistic regression",
        "TF-IDF words and pairs\n→ 30 SVD parts → logistic regression"]
for y, p, k in zip(ys, prep, ["clinical", "RNA", "text"]):
    box(3.6, y, 3.0, 1.3, f"One model per type\n{p}\nAUROC {rf[k][0]:.2f}", "#F2F2F2")
    arrow(3.0, y + 0.65, 3.6, y + 0.65)
    arrow(6.6, y + 0.65, 7.3, 3.6)
# fusion
box(7.3, 2.55, 2.4, 2.1, f"Late fusion\naverage of the three\nprobabilities\nAUROC {rf['late fusion'][0]:.2f}\nearly fusion {rf['early fusion'][0]:.2f}", "#F6D6D6")
# outputs
box(10.3, 3.75, 2.6, 1.9, f"Output 1\nrisk of death within\n5 years for each patient\n(5-year label, n = {mm['n']},\n{mm['deaths']} deaths)", "#EFE6F5")
box(10.3, 0.75, 2.6, 2.7, f"Output 2 (Part 4)\nCox survival model on\nclinical + RNA (RNA as\n10 PCs, no text), all {sv['n_cox']} patients\nhigh vs low risk HR {sv['risk_group_hr']:.2f}\n→ trial enrolment:\n{sv['events_needed']['0.7']} events for HR 0.7", "#EFE6F5")
arrow(9.7, 3.8, 10.3, 4.6)
# imaging, separate cohort
box(3.6, 0.05, 6.1, 1.05, f"Imaging (Lab 10): separate cohort, not fused\nBreastMNIST ultrasound, ResNet-18 + Grad-CAM, benign vs malignant, test AUROC {im['test_auroc']:.2f}.\n"
    "Different patients from TCGA, so it cannot enter the fusion; reported on its own.", "#FFFFFF", ec="#888888", ls="--", fs=8)
# missing data note
ax.text(0.1, 0.62, f"Missing data: training uses patients\nwith all three types ({mm['n']} of\n{mm['coverage']['5-year label']} with a 5-year label). Clinical\ngaps are imputed. If a type is missing\nat test time, late fusion averages the\ntypes that are there.", fontsize=7.8, va="center", color="#444444")
ax.set_title("Multimodal integration: death within 5 years in TCGA-BRCA", fontsize=11, weight="bold")
fig.tight_layout(); fig.savefig("../figures/fig0_schematic.png", dpi=200); plt.show()
