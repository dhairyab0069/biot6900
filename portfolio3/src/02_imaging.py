# %% [markdown]
# # Part 2: Imaging. Fine-tune a pretrained CNN on breast ultrasound, then Grad-CAM
#
# Question: can a CNN tell malignant from benign or normal breast ultrasound, and is it looking at the lesion?
# Lab 10 asked the same of colon tissue tiles and tested a planted shortcut. Here the images are real breast
# ultrasound (BreastMNIST, 224 px, from the BUSI dataset; MedMNIST v3). These are different patients from TCGA,
# so this part checks the imaging step on its own; it is not joined to the TCGA survival data.
#
# Model: ResNet-18 pretrained on ImageNet, all layers fine-tuned. Grad-CAM written out by hand on the last
# convolutional block (MONAI's GradCAM, used in Lab 10, returned the inverted map in a check: correlation -1.00
# with the hand-written version, so the hand-written one is used here).

# %%
import os, sys, json, copy, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, "..")  # common.py
import numpy as np, matplotlib.pyplot as plt
import torch, torch.nn as nn
import torchvision
from torchvision import transforms as T
import torch.nn.functional as F
from sklearn.metrics import roc_auc_score, roc_curve, confusion_matrix
import common as C

torch.manual_seed(C.SEED); np.random.seed(C.SEED)
device = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
d = np.load("../data/breastmnist_224.npz")
# BreastMNIST labels: 0 = malignant, 1 = normal or benign. Flip so 1 = malignant.
split = {k: (d[f"{k}_images"], 1 - d[f"{k}_labels"].ravel()) for k in ["train", "val", "test"]}
for k, (x, y) in split.items():
    print(f"{k:5s} {len(y)} images, malignant {int(y.sum())} ({100*y.mean():.0f}%)")
print("device:", device)

# %%
MEAN, STD = [0.485, 0.456, 0.406], [0.229, 0.224, 0.225]
train_tf = T.Compose([T.ToTensor(), T.Lambda(lambda t: t.repeat(3, 1, 1)), T.RandomHorizontalFlip(),
                      T.RandomAffine(degrees=10, translate=(0.05, 0.05), scale=(0.9, 1.1)), T.Normalize(MEAN, STD)])
eval_tf = T.Compose([T.ToTensor(), T.Lambda(lambda t: t.repeat(3, 1, 1)), T.Normalize(MEAN, STD)])

class DS(torch.utils.data.Dataset):
    def __init__(self, x, y, tf): self.x, self.y, self.tf = x, y, tf
    def __len__(self): return len(self.y)
    def __getitem__(self, i): return self.tf(self.x[i]), torch.tensor(self.y[i], dtype=torch.float32)

loaders = {k: torch.utils.data.DataLoader(DS(*split[k], train_tf if k == "train" else eval_tf), batch_size=32, shuffle=(k == "train"))
           for k in split}

model = torchvision.models.resnet18(weights=torchvision.models.ResNet18_Weights.IMAGENET1K_V1)
model.fc = nn.Linear(model.fc.in_features, 1)
model = model.to(device)
pos_weight = torch.tensor([(1 - split["train"][1].mean()) / split["train"][1].mean()], dtype=torch.float32, device=device)
loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_weight)
opt = torch.optim.AdamW(model.parameters(), lr=1e-4, weight_decay=1e-4)

@torch.no_grad()
def predict(loader_or_x, m=None):
    m = m or model; m.eval(); ps, ys = [], []
    for xb, yb in loader_or_x:
        ps.append(torch.sigmoid(m(xb.to(device))).squeeze(1).cpu().numpy()); ys.append(yb.numpy())
    return np.concatenate(ys), np.concatenate(ps)

EPOCHS, best, best_auc, hist = 15, None, -1, []
for ep in range(EPOCHS):
    model.train(); tot = 0
    for xb, yb in loaders["train"]:
        opt.zero_grad(); loss = loss_fn(model(xb.to(device)).squeeze(1), yb.to(device)); loss.backward(); opt.step()
        tot += loss.item() * len(yb)
    yv, pv = predict(loaders["val"]); auc = roc_auc_score(yv, pv)
    hist.append((ep + 1, tot / len(split["train"][1]), auc))
    if auc > best_auc: best_auc, best = auc, copy.deepcopy(model.state_dict())
    print(f"epoch {ep+1:2d}  train loss {tot/len(split['train'][1]):.3f}  val AUROC {auc:.3f}")
model.load_state_dict(best)
torch.save(best, "../results/resnet18_breastmnist.pt")
print("best validation AUROC:", round(best_auc, 3))

# %% [markdown]
# ## Test set (156 images never used for training or for picking the epoch)

# %%
yt, pt = predict(loaders["test"])
auc_test = roc_auc_score(yt, pt)
thr = 0.5
tn, fp, fn, tp = confusion_matrix(yt, pt >= thr).ravel()
print(f"test AUROC {auc_test:.3f} | sensitivity {tp/(tp+fn):.2f} | specificity {tn/(tn+fp):.2f} (threshold {thr})")
rng = np.random.default_rng(C.SEED)
boot = []
for _ in range(1000):
    i = rng.integers(0, len(yt), len(yt))
    if 0 < yt[i].sum() < len(i): boot.append(roc_auc_score(yt[i], pt[i]))
ci = np.percentile(boot, [2.5, 97.5])
print(f"95% bootstrap CI for test AUROC: {ci[0]:.3f} to {ci[1]:.3f}")

# %% [markdown]
# ## Shortcut test (Lab 10): does the model need the lesion?
# Ultrasound frames carry things that are not the lesion: borders, text, calliper marks, depth scale.
# Test the same trained model on (a) the centre only (border blacked out) and (b) the border only (centre blacked out).
# If the border alone still predicts well, the model may be using a shortcut.

# %%
def masked(x, keep):
    x = x.copy(); h, w = x.shape[1:]; b = int(0.2 * h)
    m = np.zeros_like(x[0], dtype=bool); m[b:h-b, b:w-b] = True
    if keep == "centre": x[:, ~m] = 0
    else: x[:, m] = 0
    return x

shortcut = {}
for keep in ["centre", "border"]:
    xt = masked(split["test"][0], keep)
    ld = torch.utils.data.DataLoader(DS(xt, split["test"][1], eval_tf), batch_size=64)
    yy, pp = predict(ld); shortcut[keep] = roc_auc_score(yy, pp)
    print(f"test AUROC, {keep} only: {shortcut[keep]:.3f}")

# %% [markdown]
# ## Grad-CAM (last convolutional block, for the class the model predicts) and Figure 2

# %%
model.eval()
xt_all, yt_all = split["test"]
order = np.argsort(pt)
picks = {"True positive": [i for i in order[::-1] if yt[i] == 1][:2], "False negative": [i for i in order if yt[i] == 1][:1],
         "True negative": [i for i in order if yt[i] == 0][:2], "False positive": [i for i in order[::-1] if yt[i] == 0][:1]}
_store = {}
model.layer4.register_forward_hook(lambda m, i, o: _store.__setitem__("a", o))
model.layer4.register_full_backward_hook(lambda m, gi, go: _store.__setitem__("g", go[0]))

def heat(i):
    """Grad-CAM: weight each layer4 channel by its mean gradient, sum, ReLU, upsample to 224 px.
    Target = the malignant logit if the model calls the image malignant, else minus that logit (evidence for benign)."""
    x = eval_tf(xt_all[i]).unsqueeze(0).to(device)
    model.zero_grad()
    logit = model(x)[0, 0]
    (logit if logit.item() >= 0 else -logit).backward()
    w = _store["g"].mean((2, 3), keepdim=True)
    cam = F.relu((w * _store["a"]).sum(1, keepdim=True))
    cam = F.interpolate(cam, size=(224, 224), mode="bilinear", align_corners=False)[0, 0].detach().cpu().numpy()
    return cam / (cam.max() + 1e-8)

# share of Grad-CAM weight that falls in the centre box, over all test images
centre_share = []
b = int(0.2 * 224)
for i in range(len(yt_all)):
    h = heat(i); h = h / (h.sum() + 1e-8); centre_share.append(h[b:224-b, b:224-b].sum())
centre_share = np.array(centre_share)
print(f"mean share of Grad-CAM weight in the centre 60% box: {centre_share.mean():.2f} (box is 36% of the image area)")

fig = plt.figure(figsize=(12, 6.2))
gs = fig.add_gridspec(2, 5, width_ratios=[1, 1, 1, 1, 1.25])
cells = [(lab, i) for lab, ii in picks.items() for i in ii]
for k, (lab, i) in enumerate(cells):
    ax = fig.add_subplot(gs[k // 3, k % 3])
    ax.imshow(xt_all[i], cmap="gray"); ax.imshow(heat(i), cmap="jet", alpha=0.35)
    ax.set_title(f"{lab}\nP(malignant) = {pt[i]:.2f}", fontsize=8); ax.axis("off")
axr = fig.add_subplot(gs[0, 3:]); fpr, tpr, _ = roc_curve(yt, pt)
axr.plot(fpr, tpr, color="#C44E52", label=f"Full image, AUROC {auc_test:.2f}")
for keep, col in [("centre", "#4C72B0"), ("border", "#937860")]:
    xt = masked(xt_all, keep); ld = torch.utils.data.DataLoader(DS(xt, yt_all, eval_tf), batch_size=64)
    yy, pp = predict(ld); f2, t2, _ = roc_curve(yy, pp)
    axr.plot(f2, t2, color=col, ls="--", label=f"{keep.capitalize()} only, AUROC {shortcut[keep]:.2f}")
axr.plot([0, 1], [0, 1], ls=":", color="grey"); axr.legend(fontsize=7, loc="lower right")
axr.set_xlabel("False positive rate", fontsize=8); axr.set_ylabel("True positive rate", fontsize=8)
axr.set_title("Test set ROC and shortcut test", fontsize=9)
axh = fig.add_subplot(gs[1, 3:])
axh.hist(centre_share, bins=20, color="#55A868"); axh.axvline(0.36, ls="--", color="grey")
axh.set_xlabel("Share of Grad-CAM weight inside the centre box", fontsize=8); axh.set_ylabel("Test images", fontsize=8)
axh.set_title("Where the model looks (dashed: share if spread evenly)", fontsize=9)
fig.suptitle(f"BreastMNIST ultrasound, ResNet-18 fine-tuned (test n = {len(yt)}, {int(yt.sum())} malignant)", fontsize=10)
fig.tight_layout(); fig.savefig("../figures/fig2_imaging.png", dpi=200); plt.show()

# %%
json.dump({"n_train": int(len(split["train"][1])), "n_val": int(len(split["val"][1])), "n_test": int(len(yt)),
           "best_val_auroc": round(float(best_auc), 3), "test_auroc": round(float(auc_test), 3), "test_auroc_ci95": [round(float(c), 3) for c in ci],
           "sensitivity": round(float(tp/(tp+fn)), 3), "specificity": round(float(tn/(tn+fp)), 3),
           "auroc_centre_only": round(float(shortcut["centre"]), 3), "auroc_border_only": round(float(shortcut["border"]), 3),
           "gradcam_centre_share_mean": round(float(centre_share.mean()), 3), "history": hist},
          open("../results/imaging.json", "w"), indent=1)
