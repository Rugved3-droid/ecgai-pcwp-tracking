"""Phase 2: lead-I student distilled from the filtered (bp) RHCNet teacher. Development uses ONLY the training pool
(PTB-XL folds 1-8 + CODE-15%); PTB-XL folds 9-10 are in a separate file that this script never opens.

Split inside the pool: train = PTB-XL folds 1-7 + all CODE-15%; validation (early stopping only) = PTB-XL fold 8.
PTB-XL folds are patient-disjoint by design; CODE-15% is used only for training.

Input pipeline (prereg deviation 1): unfiltered lead I at 500 Hz -> [augment, train only] -> 0.5-40 Hz Butterworth
order 2, sosfiltfilt -> resample_poly 500->250 Hz -> z-score per ECG -> [crop, train only] -> (1, 2500).
Augmentations (protocol Phase 2 step 3; parameters fixed before training, not tuned):
  amplitude x U(0.5, 1.5) always; baseline wander p .5 (2 sinusoids 0.05-0.5 Hz, total amplitude U(0, 1) x signal SD);
  Gaussian noise p .5 (SD U(0.01, 0.1) x signal SD); band-limiting p .3 (extra zero-phase order-2 low-pass at
  U(15, 35) Hz); short-window crop p .2 (keep a random 8-10 s span, zero the rest after normalisation);
  polarity flip p .5 in the FLIP variant only (targets unchanged).
Model: 1-D ResNet (stem conv 15/stride 2, 4 stages x 2 basic blocks, channels 32/64/96/128, kernel 9, stride 2 per
  stage, BatchNorm, ReLU, global average pool, linear -> 4 logits [mPAP>20, PCWP>15, PVR>3, CO]).
Loss: MSE(PCWP logit) + 0.5 * mean MSE(3 auxiliary logits) + 0.1 * RankNet on PCWP logit over in-batch pairs with
  |teacher difference| > 0.1. AdamW lr 1e-3, weight decay 1e-4, batch 128, cosine decay over 25 epochs with 1 warm-up
  epoch, early stopping on validation PCWP MSE (patience 5). Seed 20261205; torch threads 8.
Also fits the HR-only comparator (G0-2): OLS of the teacher bp PCWP logit on lead-I HR, on the whole pool (folds 1-8 + CODE).
Usage: .venv/Scripts/python -I src/phase2_train.py <project root> <variant: base|flip> [--pilot]
Writes models/student_<variant>.pt, results/phase2_history_<variant>.csv, results/phase2_hr_model.json (base run).
"""
import sys, time, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd, torch, torch.nn as nn
from scipy.signal import butter, sosfiltfilt, resample_poly

R = Path(sys.argv[1]); VAR = sys.argv[2]; PILOT = "--pilot" in sys.argv
assert VAR in ("base", "flip")
SEED = 20261205; torch.manual_seed(SEED); torch.set_num_threads(8); rng = np.random.default_rng(SEED)
OUT = ["mPAP>20", "PCWP>15", "PVR>3", "CO"]; FS = 500
SOS = butter(2, [.5, 40], "band", fs=FS, output="sos")

D = R / "data/derived"; X = np.load(D / "phase2_pool.npz")["x"]; M = pd.read_csv(D / "phase2_pool_meta.csv")
Y = M[[f"t_{o}" for o in OUT]].values.astype(np.float32)
ok = np.isfinite(Y).all(1) & np.isfinite(X).all(1); X, Y, M = X[ok], Y[ok], M[ok].reset_index(drop=True)
tr = np.where((M.src == "code15") | ((M.src == "ptbxl") & (M.fold <= 7)))[0]; va = np.where((M.src == "ptbxl") & (M.fold == 8))[0]
print(f"pool {len(M)} (dropped non-finite {int((~ok).sum())}); train {len(tr)}; val {len(va)}", flush=True)

def prep(x, aug=False, flip=False):
    """x: (B, 5000) unfiltered lead I -> (B, 1, 2500) float32."""
    x = x.astype(np.float64).copy(); B = len(x)
    if aug:
        sd = x.std(1, keepdims=True) + 1e-9; t = np.arange(x.shape[1]) / FS
        x *= rng.uniform(.5, 1.5, (B, 1))
        w = rng.random(B) < .5
        if w.any():
            f = rng.uniform(.05, .5, (w.sum(), 2, 1)); ph = rng.uniform(0, 2 * np.pi, (w.sum(), 2, 1)); a = rng.uniform(0, 1, (w.sum(), 1))
            x[w] += a * sd[w] * np.sin(2 * np.pi * f * t + ph).sum(1) / 2
        n = rng.random(B) < .5
        if n.any(): x[n] += rng.normal(size=(n.sum(), x.shape[1])) * rng.uniform(.01, .1, (n.sum(), 1)) * sd[n]
        for i in np.where(rng.random(B) < .3)[0]:
            x[i] = sosfiltfilt(butter(2, rng.uniform(15, 35), "low", fs=FS, output="sos"), x[i])
        if flip: x *= np.where(rng.random((B, 1)) < .5, -1.0, 1.0)
    x = sosfiltfilt(SOS, x, axis=1); x = resample_poly(x, 1, 2, axis=1)
    x = (x - x.mean(1, keepdims=True)) / (x.std(1, keepdims=True) + 1e-9)
    if aug:
        for i in np.where(rng.random(B) < .2)[0]:
            L = int(rng.uniform(8, 10) * 250); s = rng.integers(0, x.shape[1] - L + 1); m = np.zeros(x.shape[1], bool); m[s:s + L] = True; x[i, ~m] = 0
    return torch.from_numpy(x[:, None, :].astype(np.float32))

class Block(nn.Module):
    def __init__(s, ci, co, st):
        super().__init__()
        s.c1 = nn.Conv1d(ci, co, 9, st, 4, bias=False); s.b1 = nn.BatchNorm1d(co); s.c2 = nn.Conv1d(co, co, 9, 1, 4, bias=False); s.b2 = nn.BatchNorm1d(co)
        s.sk = nn.Sequential(nn.Conv1d(ci, co, 1, st, bias=False), nn.BatchNorm1d(co)) if (st != 1 or ci != co) else nn.Identity()
    def forward(s, x): return torch.relu(s.b2(s.c2(torch.relu(s.b1(s.c1(x))))) + s.sk(x))
class Student(nn.Module):
    def __init__(s, ch=(32, 64, 96, 128)):
        super().__init__()
        L = [nn.Conv1d(1, ch[0], 15, 2, 7, bias=False), nn.BatchNorm1d(ch[0]), nn.ReLU()]; c = ch[0]
        for co in ch: L += [Block(c, co, 2), Block(co, co, 1)]; c = co
        s.f = nn.Sequential(*L); s.h = nn.Linear(c, 4)
    def forward(s, x): return s.h(s.f(x).mean(-1))

def loss_fn(p, y):
    l = ((p[:, 1] - y[:, 1]) ** 2).mean() + .5 * ((p[:, [0, 2, 3]] - y[:, [0, 2, 3]]) ** 2).mean()
    dt = y[:, 1:2] - y[:, 1:2].T; dp = p[:, 1:2] - p[:, 1:2].T; m = dt.abs() > .1
    return l + .1 * (nn.functional.softplus(-torch.sign(dt[m]) * dp[m]).mean() if m.any() else 0)

net = Student(); npar = sum(p.numel() for p in net.parameters()); print(f"variant {VAR}; parameters {npar:,}", flush=True)
BS, EP, PAT = 128, 25, 5; steps = EP * int(np.ceil(len(tr) / BS))
opt = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=1e-4)
warm = int(np.ceil(len(tr) / BS)); sched = torch.optim.lr_scheduler.LambdaLR(opt, lambda k: min(1, (k + 1) / warm) * .5 * (1 + np.cos(np.pi * min(k, steps) / steps)))
Xv = torch.cat([prep(X[va[i:i + 512]]) for i in range(0, len(va), 512)]); Yv = torch.from_numpy(Y[va])

if PILOT:
    net.train(); t0 = time.time(); idx = rng.permutation(tr)[:20 * BS]
    for b in range(20):
        j = idx[b * BS:(b + 1) * BS]; xb = prep(X[j], True, VAR == "flip"); opt.zero_grad(); loss_fn(net(xb), torch.from_numpy(Y[j])).backward(); opt.step()
    dt = (time.time() - t0) / 20; print(f"PILOT {dt:.3f} s/batch -> {dt * len(tr) / BS / 60:.1f} min/epoch; max {EP} epochs = {dt * len(tr) / BS * EP / 3600:.1f} h", flush=True); sys.exit()

hist, best, bad = [], np.inf, 0; MP = R / "models"; MP.mkdir(exist_ok=True); t0 = time.time()
for ep in range(EP):
    net.train(); perm = rng.permutation(tr); tl = []
    for b in range(0, len(perm), BS):
        j = perm[b:b + BS]
        if len(j) < 2: continue
        xb = prep(X[j], True, VAR == "flip"); opt.zero_grad(); l = loss_fn(net(xb), torch.from_numpy(Y[j])); l.backward(); opt.step(); sched.step(); tl.append(l.item())
    net.eval()
    with torch.no_grad(): pv = torch.cat([net(Xv[i:i + 512]) for i in range(0, len(Xv), 512)])
    vm = ((pv[:, 1] - Yv[:, 1]) ** 2).mean().item(); vr = np.corrcoef(pv[:, 1].numpy(), Yv[:, 1].numpy())[0, 1]
    hist.append(dict(epoch=ep + 1, train_loss=np.mean(tl), val_mse_pcwp=vm, val_r_pcwp=vr, minutes=(time.time() - t0) / 60)); print(hist[-1], flush=True)
    if vm < best: best, bad = vm, 0; torch.save(net.state_dict(), MP / f"student_{VAR}.pt")
    else:
        bad += 1
        if bad >= PAT: break
pd.DataFrame(hist).to_csv(R / f"results/phase2_history_{VAR}.csv", index=False)
h = hashlib.sha256((MP / f"student_{VAR}.pt").read_bytes()).hexdigest()
print(f"DONE variant {VAR}; best val MSE {best:.4f}; epochs run {len(hist)}; weights sha256 {h}", flush=True)
if VAR == "base":
    m = M.iloc[tr.tolist() + va.tolist()]; m = m[np.isfinite(m.hr)]
    A = np.c_[np.ones(len(m)), m.hr.values]; coef = np.linalg.lstsq(A, m["t_PCWP>15"].values, rcond=None)[0]
    json.dump(dict(intercept=float(coef[0]), slope_per_bpm=float(coef[1]), n=int(len(m)), fitted_on="pool: PTB-XL folds 1-8 + CODE-15%",
                   target="teacher bp PCWP>15 logit", hr="60/median RR, src/features.py rpeaks, unfiltered lead I"),
              open(R / "results/phase2_hr_model.json", "w"), indent=1)
json.dump(dict(variant=VAR, sha256=h, parameters=npar, best_val_mse=best, epochs=len(hist)), open(R / f"results/phase2_student_{VAR}.json", "w"), indent=1)
