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

def run(blocks, y, cv, groups=None):
    """blocks: dict name -> X. Returns per-fold AUROC for each single type, late fusion and early fusion,
    plus pooled out-of-fold early-fusion predictions."""
    names = list(blocks)
    out = {k: [] for k in names + ["late fusion", "early fusion"]}
    oof = np.zeros(len(y)); cnt = np.zeros(len(y))
    for tr, te in cv.split(np.zeros(len(y)), y, groups):
        P, A_tr, A_te = [], [], []
        for n in names:
            a, b = block_fit_transform(n, tr, te, blocks[n])
            p = lr().fit(a, y[tr]).predict_proba(b)[:, 1]
            out[n].append(roc_auc_score(y[te], p)); P.append(p); A_tr.append(a); A_te.append(b)
        out["late fusion"].append(roc_auc_score(y[te], np.mean(P, 0)))
        pe = lr().fit(np.hstack(A_tr), y[tr]).predict_proba(np.hstack(A_te))[:, 1]
        out["early fusion"].append(roc_auc_score(y[te], pe)); oof[te] += pe; cnt[te] += 1
    return {k: np.array(v) for k, v in out.items()}, oof / np.maximum(cnt, 1)

cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=C.SEED)
main, oof_early = run({"clinical": Xc, "RNA": Xr, "text": Xt}, y, cv)
no_text, oof_nt = run({"clinical": Xc, "RNA": Xr}, y, cv)
print("clinical + RNA + text (5-fold x 10):")
for k, v in main.items(): print(f"  {k:14s} AUROC {v.mean():.3f} ± {v.std():.3f}")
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
    rows.append((gname, n, pos, round(roc_auc_score(y[m], oof_nt[m]), 3) if ok else np.nan))
sub = pd.DataFrame(rows, columns=["subtype", "n", "deaths", "AUROC"])
print(sub.to_string(index=False))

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
           "subtypes": sub.to_dict(orient="records"), "coverage": {k: len(v) for k, v in sets.items()}},
          open("../results/multimodal.json", "w"), indent=1)
