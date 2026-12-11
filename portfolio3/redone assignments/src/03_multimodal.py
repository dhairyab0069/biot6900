# %% [markdown]
# # Part 3: Multimodal fusion on real TCGA-BRCA
#
# Question: does combining data types predict death within 5 years better than any one type?
# Lab 11 asked this, but that notebook ran on its synthetic stand-in. Here the same strategies (one model per data
# type, late fusion, early fusion) run on the real TCGA-BRCA files: clinical data at diagnosis, RNA-seq,
# protein (RPPA) and the pathology report text from Part 1. There is no slide-image branch: real slide features
# for these patients are not available here, and the ultrasound images in Part 2 come from different patients.
#
# Models are logistic regressions (L2), not Lab 11's MLP: with about 100 deaths, a small linear model overfits less.
# Every scaler, gene filter and PCA is fitted on the training folds only.

# %%
import os, sys, json, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "..")  # common.py
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA, TruncatedSVD
from sklearn.impute import SimpleImputer
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
import common as C

y_all = C.five_year_label(C.survival())
clin = C.clinical()
rna = C.omics("rna_hiseq")
prot = C.omics("protein_rppa")
text = C.reports()
sets = {"5-year label": set(y_all.index), "clinical": set(clin.dropna(subset=["age", "stage"]).index),
        "RNA": set(rna.index), "protein": set(prot.index), "report text": set(text.index)}
for k, v in sets.items():
    print(f"{k:14s} {len(v)} patients")
base = sets["5-year label"] & sets["clinical"] & sets["RNA"] & sets["report text"]
with_prot = base & sets["protein"]
print("label + clinical + RNA + text:", len(base), "| also protein:", len(with_prot))

# %% [markdown]
# Protein data covers fewer patients, so the main comparison uses the patients with clinical, RNA and text
# (missing protein would drop about a third of them). Protein is tested separately on its smaller matched set.

# %%
ids = sorted(base)
y = y_all.loc[ids].values
site = clin.loc[ids, "site"].values
CLIN_COLS = ["age", "stage", "nodes_pos", "er_pos", "pr_pos", "her2_pos"]
Xc = clin.loc[ids, CLIN_COLS].values.astype(float)
Xr = np.log2(rna.loc[ids].values + 1) if rna.values.max() > 100 else rna.loc[ids].values  # Xena file is already log2(x+1)
Xr = np.nan_to_num(Xr)
Xt = text.loc[ids].values
print("patients:", len(ids), "| died within 5 years:", int(y.sum()), f"({100*y.mean():.0f}%)")

def block_fit_transform(name, tr, te, X):
    """Fit the per-type preprocessing on train rows only; return train and test matrices."""
    if name == "clinical":
        imp = SimpleImputer(strategy="median").fit(X[tr]); sc = StandardScaler().fit(imp.transform(X[tr]))
        return sc.transform(imp.transform(X[tr])), sc.transform(imp.transform(X[te]))
    if name == "RNA":
        var = X[tr].var(0); keep = np.argsort(var)[-2000:]           # 2000 most variable genes, chosen on train
        sc = StandardScaler().fit(X[tr][:, keep]); pca = PCA(30, random_state=C.SEED).fit(sc.transform(X[tr][:, keep]))
        return pca.transform(sc.transform(X[tr][:, keep])), pca.transform(sc.transform(X[te][:, keep]))
    if name == "protein":
        imp = SimpleImputer(strategy="median").fit(X[tr]); sc = StandardScaler().fit(imp.transform(X[tr]))
        pca = PCA(20, random_state=C.SEED).fit(sc.transform(imp.transform(X[tr])))
        f = lambda Z: pca.transform(sc.transform(imp.transform(Z)))
        return f(X[tr]), f(X[te])
    if name == "text":
        vec = TfidfVectorizer(ngram_range=(1, 2), min_df=5, max_df=0.9, sublinear_tf=True, token_pattern=r"(?u)\b[a-zA-Z][a-zA-Z]+\b")
        svd = TruncatedSVD(30, random_state=C.SEED)
        A = svd.fit_transform(vec.fit_transform(X[tr])); B = svd.transform(vec.transform(X[te]))
        sc = StandardScaler().fit(A); return sc.transform(A), sc.transform(B)

def lr():
    return LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000)

def logit(p): p = np.clip(p, 1e-6, 1 - 1e-6); return np.log(p / (1 - p))

def run(blocks, y, cv, groups=None):
    """blocks: dict name -> X. Returns per-fold AUROC for each single type, late fusion and early fusion,
    plus pooled out-of-fold predictions (averaged over repeats) for every model.
    Also: late fusion when one data type is missing for the test patient (average of the types that are there),
    and a prior-corrected late fusion for calibration: class_weight='balanced' trains as if half the patients died,
    so each probability is shifted back to the training-fold death rate (logit + log(pi / (1 - pi)))."""
    names = list(blocks)
    out = {k: [] for k in names + ["late fusion", "early fusion"] + [f"late fusion, {n} missing" for n in names if len(names) > 2]}
    oof = {k: np.zeros(len(y)) for k in names + ["late fusion", "early fusion", "late fusion corrected"]}
    cnt = np.zeros(len(y))
    for tr, te in cv.split(np.zeros(len(y)), y, groups):
        P, Pc, A_tr, A_te = [], [], [], []
        shift = np.log(y[tr].mean() / (1 - y[tr].mean()))
        for n in names:
            a, b = block_fit_transform(n, tr, te, blocks[n])
            p = lr().fit(a, y[tr]).predict_proba(b)[:, 1]
            out[n].append(roc_auc_score(y[te], p)); P.append(p); A_tr.append(a); A_te.append(b)
            Pc.append(1 / (1 + np.exp(-(logit(p) + shift)))); oof[n][te] += p
        late = np.mean(P, 0)
        out["late fusion"].append(roc_auc_score(y[te], late)); oof["late fusion"][te] += late
        oof["late fusion corrected"][te] += np.mean(Pc, 0)
        if len(names) > 2:
            for j, n in enumerate(names):
                out[f"late fusion, {n} missing"].append(roc_auc_score(y[te], np.mean([P[i] for i in range(len(names)) if i != j], 0)))
        pe = lr().fit(np.hstack(A_tr), y[tr]).predict_proba(np.hstack(A_te))[:, 1]
        out["early fusion"].append(roc_auc_score(y[te], pe)); oof["early fusion"][te] += pe; cnt[te] += 1
    return {k: np.array(v) for k, v in out.items()}, {k: v / np.maximum(cnt, 1) for k, v in oof.items()}

cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=C.SEED)
main, oof_main = run({"clinical": Xc, "RNA": Xr, "text": Xt}, y, cv)
no_text, oof_nt2 = run({"clinical": Xc, "RNA": Xr}, y, cv)
print("clinical + RNA + text (5-fold x 10):")
for k, v in main.items(): print(f"  {k:28s} AUROC {v.mean():.3f} ± {v.std():.3f}")
print("clinical + RNA only:")
for k in ["late fusion", "early fusion"]: print(f"  {k:14s} AUROC {no_text[k].mean():.3f} ± {no_text[k].std():.3f}")

# %% [markdown]
# ## Same models on hospitals they have not seen (Part 1 found the text learns the hospital)

# %%
grp = {"with text": {k: [] for k in main}, "without text": {k: [] for k in no_text}}
for rep in range(10):
    g = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep)
    r1, _ = run({"clinical": Xc, "RNA": Xr, "text": Xt}, y, g, site)
    r2, _ = run({"clinical": Xc, "RNA": Xr}, y, g, site)
    for k in r1: grp["with text"][k].extend(r1[k])
    for k in r2: grp["without text"][k].extend(r2[k])
grp = {s: {k: np.array(v) for k, v in d.items()} for s, d in grp.items()}
for s, d in grp.items():
    print(s, {k: f"{np.nanmean(v):.3f} ± {np.nanstd(v):.3f}" for k, v in d.items()})

# %% [markdown]
# ## Protein, on the smaller matched set

# %%
ids_p = sorted(with_prot)
yp = y_all.loc[ids_p].values
idx = [ids.index(i) for i in ids_p]
prot_res, _ = run({"clinical": Xc[idx], "RNA": Xr[idx], "protein": prot.loc[ids_p].values}, yp, cv)
print("patients with protein:", len(ids_p), "| deaths:", int(yp.sum()))
for k, v in prot_res.items(): print(f"  {k:14s} AUROC {v.mean():.3f} ± {v.std():.3f}")

# %% [markdown]
# ## Subgroups (PAM50 subtype), early fusion of clinical + RNA, pooled out-of-fold predictions

# %%
pam = clin.loc[ids, "pam50"].fillna("unknown").values
rows = []
for gname in ["LumA", "LumB", "Basal", "Her2"]:
    m = pam == gname; n, pos = int(m.sum()), int(y[m].sum())
    ok = n >= 25 and 5 <= pos <= n - 5
    rows.append((gname, n, pos, round(roc_auc_score(y[m], oof_nt2["early fusion"][m]), 3) if ok else np.nan))
sub = pd.DataFrame(rows, columns=["subtype", "n", "deaths", "AUROC"])
print(sub.to_string(index=False))

# %% [markdown]
# ## Performance of the main model (late fusion of clinical + RNA + text): ROC, calibration, subgroups
# Pooled out-of-fold predictions (each patient scored by models that never saw them, averaged over 10 repeats).
# Calibration: does a predicted 30% risk mean about 30% of those patients died? Shown before and after the prior
# correction described in run(). Brier score = mean squared error of the probability (lower is better).
# Subgroups: AUROC within stage, age and PAM50 groups with at least 25 patients and 5 deaths and 5 survivors.

# %%
from sklearn.metrics import roc_curve, brier_score_loss
from sklearn.calibration import calibration_curve
best_single = max(["clinical", "RNA", "text"], key=lambda k: main[k].mean())
print("best single data type:", best_single, f"{main[best_single].mean():.3f}")
brier = {k: round(float(brier_score_loss(y, oof_main[k])), 3) for k in ["late fusion", "late fusion corrected", best_single]}
print("Brier score:", brier, "| death rate", round(float(y.mean()), 3))
print("mean predicted risk: raw", round(float(oof_main["late fusion"].mean()), 3), "| corrected", round(float(oof_main["late fusion corrected"].mean()), 3))
print("late fusion when one data type is missing at test time:")
for k in main:
    if "missing" in k: print(f"  {k:28s} AUROC {main[k].mean():.3f} ± {main[k].std():.3f}")

stage = clin.loc[ids, "stage"].values; age = clin.loc[ids, "age"].values
groups_def = {"Stage I-II": stage <= 2, "Stage III-IV": stage >= 3,
              "Age < 50": age < 50, "Age 50-64": (age >= 50) & (age < 65), "Age 65+": age >= 65,
              "LumA": pam == "LumA", "LumB": pam == "LumB", "Basal": pam == "Basal", "Her2": pam == "Her2"}
srows = []
for gname, m in groups_def.items():
    n, pos = int(m.sum()), int(y[m].sum()); ok = n >= 25 and 5 <= pos <= n - 5
    srows.append((gname, n, pos, round(roc_auc_score(y[m], oof_main["late fusion"][m]), 3) if ok else np.nan,
                  round(float(oof_main["late fusion corrected"][m].mean()), 3), round(float(y[m].mean()), 3)))
sub_main = pd.DataFrame(srows, columns=["group", "n", "deaths", "AUROC", "mean predicted risk", "observed death rate"])
print(sub_main.to_string(index=False))

fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.15]})
for k, col, lab in [("late fusion", "#C44E52", "Late fusion (clinical + RNA + text)"), ("clinical", "#4C72B0", "Clinical only"),
                    ("text", "#DD8452", "Report text only"), ("RNA", "#55A868", "RNA only")]:
    fpr, tpr, _ = roc_curve(y, oof_main[k]); ax[0].plot(fpr, tpr, color=col, label=f"{lab} ({roc_auc_score(y, oof_main[k]):.2f})")
ax[0].plot([0, 1], [0, 1], ls="--", color="grey", lw=1); ax[0].set_xlabel("False positive rate"); ax[0].set_ylabel("True positive rate")
ax[0].legend(fontsize=7.5, loc="lower right"); ax[0].set_title("A. ROC, pooled out-of-fold predictions", fontsize=10)
for k, col, lab in [("late fusion", "#C44E52", "As trained (balanced weights)"), ("late fusion corrected", "#8172B3", "Prior-corrected")]:
    fr, mp = calibration_curve(y, oof_main[k], n_bins=5, strategy="quantile")
    ax[1].plot(mp, fr, "o-", color=col, label=f"{lab}, Brier {brier[k]:.3f}")
ax[1].plot([0, 1], [0, 1], ls="--", color="grey", lw=1); ax[1].set_xlim(0, 1); ax[1].set_ylim(0, 1)
ax[1].set_xlabel("Mean predicted risk (quintiles)"); ax[1].set_ylabel("Observed death within 5 years")
ax[1].legend(fontsize=7.5, loc="upper left"); ax[1].set_title("B. Calibration, late fusion", fontsize=10)
s3 = sub_main.dropna(subset=["AUROC"]).iloc[::-1]
ax[2].barh(s3["group"] + "  (n=" + s3["n"].astype(str) + ", " + s3["deaths"].astype(str) + ")", s3["AUROC"],
           color=["#937860" if g.startswith("Stage") else "#8172B3" if g.startswith("Age") else "#55A868" for g in s3["group"]])
ax[2].axvline(0.5, ls="--", color="grey", lw=1); ax[2].axvline(main["late fusion"].mean(), ls=":", color="#C44E52", lw=1.2)
ax[2].set_xlim(0.3, 1); ax[2].set_xlabel("AUROC (dotted: all patients)"); ax[2].tick_params(axis="y", labelsize=8)
ax[2].set_title("C. Late fusion by subgroup (n, deaths)", fontsize=10)
fig.suptitle(f"Main model on real TCGA-BRCA, n = {len(ids)} ({int(y.sum())} deaths within 5 years)", fontsize=10)
fig.tight_layout(); fig.savefig("../figures/fig5_performance.png", dpi=200); plt.show()

# %% [markdown]
# ## Figure 3

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw={"width_ratios": [1.6, 1]})
labels = ["Clinical", "RNA", "Report text", "Late fusion\n(all 3)", "Early fusion\n(all 3)", "Early fusion\n(clin + RNA)"]
rand = [main["clinical"], main["RNA"], main["text"], main["late fusion"], main["early fusion"], no_text["early fusion"]]
site_ = [grp["with text"]["clinical"], grp["with text"]["RNA"], grp["with text"]["text"], grp["with text"]["late fusion"],
         grp["with text"]["early fusion"], grp["without text"]["early fusion"]]
x = np.arange(len(labels)); w = 0.38
ax[0].bar(x - w/2, [v.mean() for v in rand], w, yerr=[v.std() for v in rand], capsize=3, color="#4C72B0", label="Random folds")
ax[0].bar(x + w/2, [np.nanmean(v) for v in site_], w, yerr=[np.nanstd(v) for v in site_], capsize=3, color="#DD8452", label="Unseen hospitals")
ax[0].axhline(0.5, ls="--", color="grey", lw=1); ax[0].set_xticks(x); ax[0].set_xticklabels(labels, fontsize=8)
ax[0].set_ylim(0.3, 1); ax[0].set_ylabel("AUROC (mean ± SD)"); ax[0].legend(fontsize=8)
ax[0].set_title(f"A. Death within 5 years, n = {len(ids)} ({int(y.sum())} deaths)", fontsize=10)
s2 = sub.dropna()
ax[1].barh(s2["subtype"] + "  (n=" + s2["n"].astype(str) + ", " + s2["deaths"].astype(str) + " deaths)", s2["AUROC"], color="#55A868")
ax[1].axvline(0.5, ls="--", color="grey", lw=1); ax[1].set_xlim(0.3, 1); ax[1].set_xlabel("AUROC")
ax[1].set_title("B. Early fusion (clinical + RNA) by PAM50 subtype", fontsize=10); ax[1].tick_params(axis="y", labelsize=8)
fig.suptitle("Real TCGA-BRCA: clinical data at diagnosis, RNA-seq and pathology report text", fontsize=10)
fig.tight_layout(); fig.savefig("../figures/fig3_multimodal.png", dpi=200); plt.show()

# %%
summ = lambda d: {k: [round(float(np.nanmean(v)), 3), round(float(np.nanstd(v)), 3)] for k, v in d.items()}
json.dump({"n": len(ids), "deaths": int(y.sum()), "random_folds": summ(main), "random_folds_no_text": summ(no_text),
           "unseen_hospitals_with_text": summ(grp["with text"]), "unseen_hospitals_without_text": summ(grp["without text"]),
           "protein_set": {"n": len(ids_p), "deaths": int(yp.sum()), **summ(prot_res)},
           "subtypes": sub.to_dict(orient="records"), "best_single": best_single, "brier": brier,
           "subgroups_late_fusion": sub_main.to_dict(orient="records"), "coverage": {k: len(v) for k, v in sets.items()}},
          open("../results/multimodal.json", "w"), indent=1)
