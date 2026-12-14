"""
analyze_s1p.py  --  usage:  python analyze_s1p.py [s1p_folder] [output_folder]

For every *.s1p file it
  1. reads the CST parameter list from the header (b, nl, hc, ...),
  2. fits ONE resonance directly:  S11(f) = S_off + R / (1 + 2j*QL*(f-f0)/f0)
     -> f0, QL (robust, does not depend on where the frequency grid points fall),
  3. checks the data is physical (a passive one-port must have |S11| <= 1),
  4. only if it is physical, also reports coupling beta and unloaded Q0.
Writes results.csv, f0_vs_b.png, QL_vs_b.png (and beta/Q0 plots only if they exist).
"""
import re, sys, glob, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.stats import linregress

FOLDER = sys.argv[1] if len(sys.argv) > 1 else "data/b_sweep"
OUT = sys.argv[2] if len(sys.argv) > 2 else "results/b_sweep"
os.makedirs(OUT, exist_ok=True)
SWEEP_PARAM = "b"          # parameter that was swept
TARGET_GHZ = 11.424        # design frequency
WIN_MHZ = 40.0             # fit window around the resonance (+- MHz)
UNIT = {"HZ": 1e-9, "KHZ": 1e-6, "MHZ": 1e-3, "GHZ": 1.0}


def read_s1p(path):
    unit, fmt, params, f, s = 1.0, "MA", {}, [], []
    for line in open(path, errors="ignore"):
        line = line.strip()
        if not line:
            continue
        if line.startswith("!"):
            if "Parameters" in line:                     # CST puts the run's parameters here
                for k, v in re.findall(r"(\w+)=([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", line):
                    params[k] = float(v)
            continue
        if line.startswith("#"):
            t = line[1:].upper().split()
            unit, fmt = UNIT[t[0]], t[2]
            continue
        a, b, c = (float(x) for x in line.split()[:3])
        f.append(a * unit)
        if fmt == "RI":
            s.append(b + 1j * c)
        elif fmt == "MA":
            s.append(b * np.exp(1j * np.deg2rad(c)))
        else:                                            # DB
            s.append(10 ** (b / 20) * np.exp(1j * np.deg2rad(c)))
    return np.array(f), np.array(s), params


def model(p, f):
    f0, Q, sr, si, rr, ri = p
    return (sr + 1j * si) + (rr + 1j * ri) / (1 + 2j * Q * (f - f0) / f0)


def fit_resonance(f, s):
    # the pole is where S11 changes fastest
    k = int(np.abs(np.gradient(s, f)).argmax())
    win = (f > f[k] - WIN_MHZ * 1e-3) & (f < f[k] + WIN_MHZ * 1e-3)
    fz, z = f[win], s[win]
    s_off0 = np.median(s)
    r0 = z[np.argmax(np.abs(z - s_off0))] - s_off0
    p0 = [f[k], 5000, s_off0.real, s_off0.imag, r0.real, r0.imag]
    res = least_squares(
        lambda q: np.r_[(model(q, fz) - z).real, (model(q, fz) - z).imag],
        p0, x_scale=[1e-3, 1e3, .1, .1, 1, 1])
    f0, Q, sr, si, rr, ri = res.x
    Soff, R = sr + 1j * si, rr + 1j * ri
    rms = np.sqrt(np.mean(np.abs(model(res.x, fz) - z) ** 2))
    return f0, abs(Q), Soff, R, rms, int(win.sum())


rows = []
files = sorted(glob.glob(os.path.join(FOLDER, "*.s1p")),
               key=lambda x: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", x)])
for p in files:
    f, s, par = read_s1p(p)
    f0, QL, Soff, R, rms, npts = fit_resonance(f, s)
    smax = np.abs(s).max()
    D = abs(R) / abs(Soff)                         # circle diameter / |S_off|; physical range 0..2
    physical = (smax <= 1.02) and (D < 2)
    beta = D / (2 - D) if physical else np.nan
    rows.append(dict(file=os.path.basename(p), **par, f0_GHz=f0, QL=QL,
                     S11min_dB=20 * np.log10(np.abs(s).min()), S11max=smax,
                     S_off=abs(Soff), circle_D=D, fit_rms=rms, npts_in_fit=npts,
                     status="OK" if physical else "NON-PHYSICAL (|S11|>1)",
                     beta=beta, Q0=QL * (1 + beta) if physical else np.nan))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "results.csv"), index=False)
pd.set_option("display.width", 220)
cols = [c for c in [SWEEP_PARAM, "f0_GHz", "QL", "S11min_dB", "S11max", "S_off", "status"] if c in df]
print(df[cols].to_string())

bad = (df.status != "OK").sum()
if bad:
    print(f"\nWARNING: {bad} of {len(df)} files contain |S11| > 1, which a passive cavity cannot produce.")
    print("         f0 and QL are still fitted; beta and Q0 are left empty on purpose.")

# ---- f0 vs b sensitivity -------------------------------------------------
d = df.dropna(subset=[SWEEP_PARAM]).sort_values(SWEEP_PARAM)
lr = linregress(d[SWEEP_PARAM], d.f0_GHz)
b_target = (TARGET_GHZ - lr.intercept) / lr.slope
print(f"\nf0 vs {SWEEP_PARAM}: slope = {lr.slope:.4f} +- {lr.stderr:.4f} GHz/mm  (= MHz/um)")
print(f"{SWEEP_PARAM} for {TARGET_GHZ} GHz (linear estimate) = {b_target:.4f} mm")
print(f"1 um of {SWEEP_PARAM} moves f0 by {abs(lr.slope):.2f} MHz;  QL = {d.QL.mean():.0f} -> "
      f"half-bandwidth {d.f0_GHz.mean() * 1e3 / d.QL.mean() / 2:.2f} MHz")

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].plot(d[SWEEP_PARAM], d.f0_GHz, "o")
xx = np.linspace(d[SWEEP_PARAM].min(), d[SWEEP_PARAM].max(), 50)
ax[0].plot(xx, lr.intercept + lr.slope * xx, "r-", label=f"slope {lr.slope:.3f} MHz/um")
ax[0].axhline(TARGET_GHZ, ls="--", c="k", lw=.8)
ax[0].set_xlabel(f"{SWEEP_PARAM} (mm)"); ax[0].set_ylabel("f0 (GHz)"); ax[0].legend()
ax[1].plot(d[SWEEP_PARAM], d.f0_GHz - (lr.intercept + lr.slope * d[SWEEP_PARAM]), "o")
ax[1].axhline(0, c="k", lw=.8)
ax[1].set_xlabel(f"{SWEEP_PARAM} (mm)"); ax[1].set_ylabel("fit residual (GHz)")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "f0_vs_b.png"), dpi=200)

fig, ax = plt.subplots(figsize=(5, 4))
ax.plot(d[SWEEP_PARAM], d.QL, "o-"); ax.set_xlabel(f"{SWEEP_PARAM} (mm)"); ax.set_ylabel("loaded Q")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "QL_vs_b.png"), dpi=200)

for m, lab in [("beta", "coupling beta"), ("Q0", "unloaded Q0")]:
    if d[m].notna().any():
        fig, ax = plt.subplots(figsize=(5, 4))
        ax.plot(d[SWEEP_PARAM], d[m], "o-"); ax.set_xlabel(f"{SWEEP_PARAM} (mm)"); ax.set_ylabel(lab)
        fig.tight_layout(); fig.savefig(os.path.join(OUT, f"{m}_vs_b.png"), dpi=200)
    else:
        print(f"(no {m} plot: no physically valid files)")
