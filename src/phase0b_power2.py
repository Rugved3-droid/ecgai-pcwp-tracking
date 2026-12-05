"""Phase 0b step 6: dense within-subject design, power and false-positive rate by simulation.

No ECG and no model output is used. The only real data are the PA-like 10-s window times and PA pressures
(results/phase0b_pa_windows.csv; systemic vasodilator patients, TRM199 excluded, >= 12 windows from baseline wedge - 2 min
to on-drug wedge + 5 min). The model output is SIMULATED:

    o_ij = beta_i * zP_ij + A_i * g(t_ij) + e_ij,   e ~ AR(1)(rho) with unit marginal SD,  beta_i ~ N(beta, het^2)

  zP_ij : patient-standardised real PA pressure (PAD primary; PAM as an alternative exposure)
  g     : drift shape over the procedure (s = time since baseline wedge / interval to on-drug wedge, clipped 0..1)
  A_i   : drift amplitude in noise-SD units, A_i = A * (1 + amp_sd * N(0,1)) (common shape, patient-varying size)
  'random' drift: patient-specific smooth curve (sum of 3 random sinusoids, period >= 2x span), amplitude A

Analysis (per patient, OLS): o ~ 1 + zP + time terms; the per-patient zP coefficients are tested against 0 with a
one-sample t-test across patients (two-sided 0.05). Time terms: none, linear, quadratic, cubic, natural cubic
spline with 4 df (time on the patient's own standardised scale).

Every assumed parameter is printed. Usage: .venv/Scripts/python -I src/phase0b_power2.py <project root> [nsim]
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.signal import lfilter

R = Path(sys.argv[1]); NSIM = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
SEED = 20261204
d = pd.read_csv(R / "results/phase0b_pa_windows.csv")
w = pd.read_csv(R / "results/scg_vasodilator_pairs.csv").set_index("id")
w = w[w.d.notna() & (w.drug != "Nitric Oxide") & (w.index != "TRM199-RHC1")]

P = {}
for i, r in w.iterrows():
    g = d[(d.id == i) & d.pa & (d.t > r.t_bl - 120) & (d.t < r.t_vi + 300)].sort_values("t")
    if len(g) >= 12:
        P[i] = dict(t=g.t.values, pad=g["pad"].values, pam=g["pam"].values, T=r.t_vi - r.t_bl, t0=r.t_bl)
ids = list(P)

def nspline(x, df=4):
    """Natural cubic spline basis (truncated power form), interior knots at quantiles, no intercept."""
    k = np.quantile(x, np.linspace(0, 1, df + 1)[1:-1]); kb = [x.min(), x.max()]
    K = np.r_[kb[0], k, kb[1]]
    def dk(j):
        return (np.clip(x - K[j], 0, None) ** 3 - np.clip(x - K[-1], 0, None) ** 3) / (K[-1] - K[j])
    B = [x] + [dk(j) - dk(len(K) - 2) for j in range(len(K) - 2)]
    return np.c_[tuple(B)][:, :df]

def design(z, t, mode):
    s = (t - t.mean()) / t.std(); c = [np.ones(len(t)), z]
    if mode in ("linear", "quadratic", "cubic"): c.append(s)
    if mode in ("quadratic", "cubic"): c.append(s ** 2)
    if mode == "cubic": c.append(s ** 3)
    if mode == "spline4": c += list(nspline(s, 4).T)
    return np.c_[tuple(c)]

MODES = ["none", "linear", "quadratic", "cubic", "spline4"]
SHAPES = {
    "none": lambda s: 0 * s,
    "linear": lambda s: s,
    "saturating": lambda s: 1 - np.exp(-4 * s),
    "step@30%": lambda s: (s > .3) * 1.,
    "step@70%": lambda s: (s > .7) * 1.,
    "ramp 30-70%": lambda s: np.clip((s - .3) / .4, 0, 1),
    "rise-and-return": lambda s: np.sin(np.pi * s),
    "sigmoid@50%": lambda s: 1 / (1 + np.exp(-12 * (s - .5))),
}

def simulate(expo, beta, rho, het, shape, A, amp_sd, nsim, rng):
    """Returns per-mode rejection rate and mean estimated beta."""
    slopes = {m: np.empty((nsim, len(ids))) for m in MODES}
    for k, i in enumerate(ids):
        p = P[i]; t = p["t"]; x = p[expo]; z = (x - x.mean()) / x.std(); n = len(t)
        s = np.clip((t - p["t0"]) / p["T"], 0, 1)
        e = lfilter([np.sqrt(1 - rho ** 2)], [1, -rho], rng.normal(size=(nsim, n)), axis=1)
        e[:, 0] = rng.normal(size=nsim)  # stationary start (approximately; first sample only)
        b = beta + het * rng.normal(size=(nsim, 1))
        if shape == "random":
            span = t.max() - t.min() + 1e-9; dr = np.zeros((nsim, n))
            for _ in range(3):
                per = span * rng.uniform(2, 6, (nsim, 1)); ph = rng.uniform(0, 2 * np.pi, (nsim, 1))
                dr += np.sin(2 * np.pi * (t - t.min()) / per + ph)
            dr /= np.sqrt(1.5); dr -= dr.mean(1, keepdims=True)
        else:
            dr = np.broadcast_to(SHAPES[shape](s), (nsim, n))
        a = A * (1 + amp_sd * rng.normal(size=(nsim, 1)))
        o = b * z + a * dr + e
        for m in MODES:
            X = design(z, t, m); Pi = np.linalg.pinv(X)
            slopes[m][:, k] = o @ Pi[1]
    out = {}
    for m in MODES:
        sl = slopes[m]; tt = sl.mean(1) / (sl.std(1, ddof=1) / np.sqrt(sl.shape[1]))
        pv = 2 * stats.t.sf(np.abs(tt), sl.shape[1] - 1)
        out[m] = ((pv < .05).mean(), sl.mean())
    return out

rng = np.random.default_rng(SEED)
J = pd.DataFrame([dict(id=i, n=len(P[i]["t"]), span_min=(P[i]["t"].max() - P[i]["t"].min()) / 60,
                       r_pad_time=np.corrcoef(P[i]["t"], P[i]["pad"])[0, 1], r_pam_time=np.corrcoef(P[i]["t"], P[i]["pam"])[0, 1])
                  for i in ids])
print(f"patients {len(ids)}; windows median {J.n.median():.0f} (range {J.n.min()}-{J.n.max()}), total {J.n.sum()}; "
      f"span median {J.span_min.median():.1f} min; median r(PAD,time) {J.r_pad_time.median():+.2f}, r(PAM,time) {J.r_pam_time.median():+.2f}")
print(f"nsim per cell {NSIM}; seed {SEED}; test: one-sample t on per-patient slopes, two-sided 0.05\n")

BASE = dict(rho=.55, het=.3, A=1.5, amp_sd=.5)
print("ASSUMED (not estimable before any model is run): output noise = unit SD; AR(1) rho = 0.55 (lag-1 autocorrelation of"
      " detrended PAD across adjacent 10-s windows, used only as a placeholder); slope heterogeneity SD het = 0.3; drift amplitude"
      " A = 1.5 noise SD with patient-to-patient SD of 50% of A. beta = output change in noise SD per within-patient SD of pressure.\n")
rows = []
def run(label, expo="pad", betas=(0, .2, .3, .4, .5), shapes=("none",), **kw):
    prm = BASE | kw
    for sh in shapes:
        for b in betas:
            r = simulate(expo, b, prm["rho"], prm["het"], sh, prm["A"] if sh != "none" else 0, prm["amp_sd"], NSIM, rng)
            for m, (pw, est) in r.items():
                rows.append(dict(block=label, exposure=expo, drift=sh, beta=b, rho=prm["rho"], het=prm["het"],
                                 A=prm["A"] if sh != "none" else 0, amp_sd=prm["amp_sd"], analysis=m, reject=pw, mean_slope=est))

run("A: false positive under drift (beta=0)", betas=(0,), shapes=list(SHAPES) + ["random"])
run("B: power with drift", betas=(.2, .3, .4, .5), shapes=["none", "linear", "saturating", "step@30%", "rise-and-return", "random"])
for rho in (.8, .9): run(f"C: noise autocorrelation rho={rho}", betas=(0, .2, .3, .4, .5), shapes=["saturating"], rho=rho)
for het in (.15, .5): run(f"D: slope heterogeneity het={het}", betas=(.2, .3, .4), shapes=["saturating"], het=het)
run("E: larger drift A=3", betas=(0, .3), shapes=["saturating", "step@30%", "random"], A=3)
run("F: PAM as exposure", expo="pam", betas=(0, .2, .3, .4), shapes=["none", "saturating"])

T = pd.DataFrame(rows); T.to_csv(R / "results/phase0b_power2.csv", index=False)
pd.set_option("display.width", 220)
for blk, g in T.groupby("block", sort=False):
    print(f"== {blk}")
    print(g.pivot_table(index=["drift", "beta"], columns="analysis", values="reject", sort=False)[MODES].round(3).to_string(), "\n")
print("mean estimated slope (beta=0.3, block B), shows attenuation by time adjustment:")
print(T[(T.block.str.startswith("B")) & (T.beta == .3)].pivot_table(index="drift", columns="analysis", values="mean_slope", sort=False)[MODES].round(3).to_string())
mc = 1.96 * np.sqrt(.05 * .95 / NSIM)
print(f"\nMonte Carlo 95% half-width at a true rate of 0.05: +/-{mc:.3f}; at 0.80: +/-{1.96*np.sqrt(.16/NSIM):.3f}")
