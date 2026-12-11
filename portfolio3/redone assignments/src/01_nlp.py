# %% [markdown]
# # Part 1: Clinical NLP on breast cancer pathology reports
#
# Question: how well does the text of the pathology report, written at diagnosis, predict death within 5 years?
# Lab 9 asked the same thing for a synthetic HIV cohort. Here the notes are real TCGA-BRCA pathology reports
# (OCR text from Kefeli et al. 2024, TCGA-Reports), matched to TCGA survival by patient barcode.
#
# Two models, as in Lab 9: (A) features pulled out of the text by rules (stage, nodes, size, grade, receptors),
# (B) the whole text as TF-IDF words. Then the leakage and shortcut checks from Labs 9 and 10.

# %%
import os, re, sys, json, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "..")  # common.py
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sklearn.feature_extraction.text import TfidfVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, roc_curve
import common as C

surv = C.survival()
y_all = C.five_year_label(surv)
text_all = C.reports()
clin = C.clinical()
ids = sorted(set(y_all.index) & set(text_all.index))
y = y_all.loc[ids].values
text = text_all.loc[ids]
site = clin.reindex(ids)["site"].fillna("NA").values
print("patients with a report and a known 5-year status:", len(ids), "| died within 5 years:", int(y.sum()))
print("left out (censored before 5 years):", int(text_all.index.isin(surv.index).sum() - len(ids)))
print("median report length (characters):", int(text.str.len().median()))

# %% [markdown]
# ## A. Rule-based features from the report text (as in Lab 9's feature extraction)

# %%
def first_num(pat, s, cast=float):
    m = re.search(pat, s, flags=re.I)
    return cast(m.group(1)) if m else np.nan

def extract(s):
    t = s.replace("\n", " ")
    f = {}
    f["pT"] = first_num(r"\bp?T\s?([0-4])[a-d]?\b", t)
    f["pN"] = first_num(r"\bp?N\s?([0-3])[a-c]?\b", t)
    f["tumor_cm"] = first_num(r"(\d+(?:\.\d+)?)\s?cm", t)
    pos = first_num(r"(\d+)\s*(?:/|of)\s*\d+\s*(?:lymph|nodes?|ln)", t)
    f["nodes_pos_text"] = pos
    f["grade"] = (
        3 if re.search(r"\b(grade\s?(3|iii)|G\s?III|poorly differentiated)\b", t, re.I) else
        2 if re.search(r"\b(grade\s?(2|ii)|G\s?II|moderately differentiated)\b", t, re.I) else
        1 if re.search(r"\b(grade\s?(1|i)|G\s?I|well differentiated)\b", t, re.I) else np.nan)
    f["lymphovascular"] = 1.0 if re.search(r"(lymphovascular|angiolymphatic|vascular) invasion\s*(:|is)?\s*(present|identified)", t, re.I) else 0.0
    f["lobular"] = 1.0 if re.search(r"lobular carcinoma", t, re.I) else 0.0
    f["er_neg_text"] = 1.0 if re.search(r"(estrogen receptor|\bER\b)[^.]{0,40}negative", t, re.I) else 0.0
    f["her2_pos_text"] = 1.0 if re.search(r"(her-?2|her2/neu)[^.]{0,40}(positive|3\+|amplified)", t, re.I) else 0.0
    return f

X_rule = pd.DataFrame([extract(s) for s in text], index=ids)
X_rule.loc[X_rule["tumor_cm"] > 20, "tumor_cm"] = np.nan  # OCR noise
print("share of reports where each feature was found:")
print(X_rule.replace(0, np.nan).notna().mean().round(2).to_string())

# %% [markdown]
# ## B. Whole text as TF-IDF words. Repeated 5-fold cross-validation (10 repeats), AUROC on held-out folds.

# %%
cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=C.SEED)

def tfidf_model(stop=None):
    return make_pipeline(TfidfVectorizer(lowercase=True, ngram_range=(1, 2), min_df=5, max_df=0.9, sublinear_tf=True,
                                         token_pattern=r"(?u)\b[a-zA-Z][a-zA-Z]+\b", stop_words=stop),
                         LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000))

def rule_model():
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                         LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000))

def cv_auc(model, X, y, cv=cv, groups=None):
    aucs, oof = [], np.zeros(len(y)); n = np.zeros(len(y))
    for tr, te in cv.split(X, y, groups):
        Xtr = X.iloc[tr] if hasattr(X, "iloc") else X[tr]
        Xte = X.iloc[te] if hasattr(X, "iloc") else X[te]
        p = model.fit(Xtr, y[tr]).predict_proba(Xte)[:, 1]
        aucs.append(roc_auc_score(y[te], p)); oof[te] += p; n[te] += 1
    return np.array(aucs), oof / np.maximum(n, 1)

res = {}
a_rule, oof_rule = cv_auc(rule_model(), X_rule, y)
a_txt, oof_txt = cv_auc(tfidf_model(), text, y)
res["rule_features"] = (a_rule.mean(), a_rule.std())
res["tfidf_text"] = (a_txt.mean(), a_txt.std())
for k, (m, s) in res.items():
    print(f"{k:28s} AUROC {m:.3f} ± {s:.3f}")

# %% [markdown]
# ## C. What does the text model rely on? Leakage check (Lab 9)
# A report is written at diagnosis, so words about later events (recurrence, metastasis found later, autopsy, death)
# should not be there. If they are, they give the answer away, as intubation and comfort care did in Lab 9.

# %%
full = tfidf_model().fit(text, y)
vec, lr = full.named_steps["tfidfvectorizer"], full.named_steps["logisticregression"]
coef = pd.Series(lr.coef_[0], index=vec.get_feature_names_out()).sort_values()
print("top words for death within 5 years:\n", coef.tail(20)[::-1].round(2).to_string())
print("\ntop words for surviving 5 years:\n", coef.head(15).round(2).to_string())

# "metastatic carcinoma in 2 of 15 lymph nodes" is staging at diagnosis, not a later event, so metastasis words are not on this list.
LEAK = r"\b(autopsy|expired|deceased|death|died|recurren\w*|hospice|palliative|progression)\b"
has_leak = text.str.contains(LEAK, case=False, regex=True)
print("\nreports that use a later-event word:", int(has_leak.sum()), "of", len(text),
      f"| 5-year death rate with: {y[has_leak.values].mean():.2f}, without: {y[~has_leak.values].mean():.2f}")
text_noleak = text.str.replace(LEAK, " ", case=False, regex=True)
a_nl, oof_nl = cv_auc(tfidf_model(), text_noleak, y)
res["tfidf_later_event_words_removed"] = (a_nl.mean(), a_nl.std())
print(f"AUROC with later-event words removed: {a_nl.mean():.3f} ± {a_nl.std():.3f}")

# %% [markdown]
# ## D. Shortcut check: the hospital (Lab 10's question in text form)
# Each TCGA hospital (tissue source site) has its own report template, and hospitals differ in follow-up and outcome.
# If the model is learning the hospital, it will drop when tested on hospitals it has never seen.
# So: (1) how well does the site code alone predict death? (2) cross-validation grouped by site.

# %%
site_X = pd.get_dummies(pd.Series(site, index=ids)).astype(float)
a_site, _ = cv_auc(make_pipeline(LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000)), site_X, y)
res["site_code_only"] = (a_site.mean(), a_site.std())
print(f"site code alone AUROC: {a_site.mean():.3f} ± {a_site.std():.3f}  (number of sites: {len(set(site))})")

gcv_aucs = []
for rep in range(10):
    g = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep)
    a, _ = cv_auc(tfidf_model(), text_noleak, y, cv=g, groups=site)
    gcv_aucs.extend(a)
gcv_aucs = np.array(gcv_aucs)
rule_g = []
for rep in range(10):
    g = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=rep)
    a, _ = cv_auc(rule_model(), X_rule, y, cv=g, groups=site)
    rule_g.extend(a)
res["rule_unseen_hospitals"] = (np.nanmean(rule_g), np.nanstd(rule_g))
print(f"rule features on hospitals they have not seen: AUROC {np.nanmean(rule_g):.3f} ± {np.nanstd(rule_g):.3f}")
# Why the site matters: the 5-year label needs either a death or more than 5 years of follow-up, so hospitals
# with short follow-up contribute mostly deaths. Death rate by site among the labelled patients:
by_site = pd.DataFrame({"site": site, "y": y}).groupby("site")["y"].agg(["size", "mean"]).sort_values("size", ascending=False)
print(by_site.head(10).round(2).to_string())
res["tfidf_unseen_hospitals"] = (np.nanmean(gcv_aucs), np.nanstd(gcv_aucs))
print(f"text model on hospitals it has not seen: AUROC {np.nanmean(gcv_aucs):.3f} ± {np.nanstd(gcv_aucs):.3f}")

# %% [markdown]
# ## Figure 1: ROC curves (out-of-fold predictions, averaged over the 10 repeats)

# %%
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), gridspec_kw={"width_ratios": [1, 1.1, 0.9]})
for name, oof, col in [("Rule features", oof_rule, "#4C72B0"), ("TF-IDF text", oof_txt, "#DD8452"),
                       ("TF-IDF, later-event words removed", oof_nl, "#55A868")]:
    fpr, tpr, _ = roc_curve(y, oof)
    ax[0].plot(fpr, tpr, color=col, label=f"{name} (AUROC {roc_auc_score(y, oof):.2f})")
ax[0].plot([0, 1], [0, 1], ls="--", color="grey", lw=1)
ax[0].set_xlabel("False positive rate"); ax[0].set_ylabel("True positive rate")
ax[0].set_title("A. Death within 5 years from the pathology report", fontsize=10); ax[0].legend(fontsize=8, loc="lower right")
names = ["Rule\nfeatures", "Rule,\nunseen\nhospitals", "TF-IDF\ntext", "Later-event\nwords\nremoved", "TF-IDF,\nunseen\nhospitals", "Site code\nonly"]
keys = ["rule_features", "rule_unseen_hospitals", "tfidf_text", "tfidf_later_event_words_removed", "tfidf_unseen_hospitals", "site_code_only"]
ax[1].bar(names, [res[k][0] for k in keys], yerr=[res[k][1] for k in keys], color=["#4C72B0", "#4C72B0", "#DD8452", "#55A868", "#8172B3", "#937860"], capsize=4)
ax[1].axhline(0.5, ls="--", color="grey", lw=1); ax[1].set_ylim(0.3, 1); ax[1].set_ylabel("AUROC (mean ± SD, 50 folds)")
ax[1].set_title("B. Leakage and hospital checks", fontsize=10); ax[1].tick_params(axis="x", labelsize=8)
# C. Which words drive the text model (coefficients of the model fitted on all reports)
top = pd.concat([coef.head(10), coef.tail(10)])
ax[2].barh(top.index, top.values, color=["#4C72B0" if v < 0 else "#C44E52" for v in top.values])
ax[2].axvline(0, color="grey", lw=1); ax[2].tick_params(axis="y", labelsize=7)
ax[2].set_xlabel("Logistic regression coefficient\n(red: death within 5 years, blue: survival)", fontsize=8)
ax[2].set_title("C. Words that drive the text model", fontsize=10)
fig.suptitle(f"TCGA-BRCA pathology reports, n = {len(ids)} patients ({int(y.sum())} died within 5 years)", fontsize=10)
fig.tight_layout(); fig.savefig("../figures/fig1_nlp.png", dpi=200); plt.show()

# %%
json.dump({"n": len(ids), "deaths": int(y.sum()), "auroc": {k: [round(float(m), 3), round(float(s), 3)] for k, (m, s) in res.items()},
           "reports_with_later_event_word": int(has_leak.sum()),
           "top_death_words": coef.tail(15)[::-1].round(3).to_dict(), "top_survival_words": coef.head(15).round(3).to_dict()},
          open("../results/nlp.json", "w"), indent=1)
pd.DataFrame({"patient": ids, "text_risk_oof": oof_nl}).to_csv("../results/nlp_oof.csv", index=False)
