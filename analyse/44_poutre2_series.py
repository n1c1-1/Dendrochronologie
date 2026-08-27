"""Poutre 2 : series de largeurs sur plusieurs rayons + test de signification."""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy")); H, W = G.shape
rng = np.random.default_rng(1)
ST = 0.5

def strip(cx, cy, ang, r0, r1, hw=40):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, ST); off = np.arange(-hw, hw+1, 1.)
    X = cx + r[:, None]*u[0] + off[None, :]*n[0]
    Y = cy + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
    V[(X < 1) | (X >= W-2) | (Y < 1) | (Y >= H-2)] = np.nan
    return r, V

def stack(V):
    hp = lambda v: v - gaussian_filter1d(np.nan_to_num(v), 35.0/ST)
    cols = [hp(V[:, j]) for j in range(V.shape[1])]
    ref = cols[len(cols)//2]; MAX = int(35/ST); acc = np.zeros(len(ref))
    for c in cols:
        a_, b_ = np.nan_to_num(ref), np.nan_to_num(c); bb, bs = -2, 0
        for s in range(-MAX, MAX+1, 2):
            y = np.roll(b_, s)
            if a_.std() < 1e-9 or y.std() < 1e-9: continue
            rr = float(np.corrcoef(a_, y)[0, 1])
            if rr > bb: bb, bs = rr, s
        acc += np.roll(c, bs)
    return acc/V.shape[1]

def detect(r, p, prom=0.42, dmin=13):
    rms = np.sqrt(uniform_filter1d(p*p, int(260/ST))+1e-12)
    z = gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), 2.2/ST*0.6)
    m, _ = find_peaks(-z, prominence=prom, distance=int(dmin/ST))
    return r[m], z

def bpi(v, n=5):
    v = np.asarray(v, float)
    if len(v) < n+2: return None
    mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

def maxcorr(x, y, maxlag=25, minn=30):
    best = -2
    for lag in range(-maxlag, maxlag+1):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < minn or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        best = max(best, float(np.corrcoef(xi[:n], yi[:n])[0, 1]))
    return best

def outer_r(cx, cy, ang):
    r, V = strip(cx, cy, ang, 150, 5200, hw=20)
    lum = gaussian_filter1d(np.nan_to_num(np.nanmean(V, axis=1)), 30/ST)
    ref = np.nanmedian(lum[:int(1500/ST)])
    k = len(r)-1
    while k > int(700/ST) and not (lum[k-int(100/ST):k] < 0.45*ref).all(): k -= 1
    return r[k] if k > int(700/ST) else r[-1]

ANGLES = [-158, -142, -126, -110, -94, -78, -62, -46, -30]
CANDS = [(3800., 5050.), (3771., 5464.), (3700., 4900.), (3900., 5200.)]

results = {}
for (cx, cy) in CANDS:
    SER = {}
    for a in ANGLES:
        ro = outer_r(cx, cy, a)
        if ro < 1200: continue
        r, V = strip(cx, cy, a, 200, ro-40)
        rr, z = detect(r, stack(V))
        if len(rr) >= 35: SER[a] = rr
    if len(SER) < 5:
        print(f"centre ({cx:.0f},{cy:.0f}) : trop peu de rayons"); continue
    B = {a: bpi(np.diff(v)) for a, v in SER.items()}
    B = {k: v for k, v in B.items() if v is not None}
    rs = [maxcorr(B[a], B[b]) for a, b in itertools.combinations(B, 2)]
    rs = [x for x in rs if x > -2]
    ns = [len(v) for v in SER.values()]
    results[(cx, cy)] = (np.median(rs), SER, rs)
    print(f"centre ({cx:.0f},{cy:.0f}) : {len(SER)} rayons, "
          f"cernes {min(ns)}-{max(ns)}, correlation mediane {np.median(rs):.3f}")

(cx, cy), (med, SER, rs) = max(results.items(), key=lambda kv: kv[1][0])
print(f"\nMEILLEUR CENTRE : ({cx:.0f},{cy:.0f})  correlation {med:.3f}")

# ---- niveau de hasard pour CES longueurs de series ----
ns = [len(v)-1 for v in SER.values()]
sim = []
for _ in range(400):
    a, b = rng.choice(ns), rng.choice(ns)
    x = bpi(np.exp(rng.normal(0, .4, a))*100)
    y = bpi(np.exp(rng.normal(0, .4, b))*100)
    c = maxcorr(x, y)
    if c > -2: sim.append(c)
sim = np.array(sim)
print(f"\n=== niveau de HASARD pour des series de {min(ns)}-{max(ns)} cernes ===")
print(f"  mediane {np.median(sim):.3f} | 90e {np.percentile(sim,90):.3f} "
      f"| 95e {np.percentile(sim,95):.3f} | 99e {np.percentile(sim,99):.3f}")
obs = np.array(rs)
print(f"\n  mes paires : mediane {np.median(obs):.3f}, max {obs.max():.3f}")
print(f"  paires > 95e centile du hasard : {(obs > np.percentile(sim,95)).sum()}/{len(obs)}")
print(f"  paires > 99e centile du hasard : {(obs > np.percentile(sim,99)).sum()}/{len(obs)}")
p = (sim >= np.median(obs)).mean()
print(f"  p-value de la mediane observee : {p:.3f}")

json.dump({"cx": cx, "cy": cy,
           "series": {str(k): v.tolist() for k, v in SER.items()},
           "corr_median": float(med),
           "chance_median": float(np.median(sim)),
           "chance_p95": float(np.percentile(sim, 95))},
          open(os.path.join(WORK, "series2b.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(17, 9))
for a, v in SER.items():
    ax[0].plot(v[1:], np.diff(v), lw=1, label=f"{a} deg ({len(v)})")
ax[0].legend(ncol=5, fontsize=8); ax[0].set_xlabel("rayon (px)")
ax[0].set_ylabel("largeur (px)"); ax[0].grid(alpha=.3)
ax[0].set_title(f"Poutre 2 — largeurs de cernes, centre ({cx:.0f},{cy:.0f})",
                fontweight="bold")
ax[1].hist(sim, bins=40, alpha=.7, label="hasard", color="#c1443c")
ax[1].hist(obs, bins=20, alpha=.8, label="mes paires", color="#3b6ea5")
ax[1].axvline(np.percentile(sim, 95), color="k", ls="--", label="95e c. du hasard")
ax[1].legend(); ax[1].set_xlabel("correlation max (decalage libre)")
ax[1].set_title("Accord entre rayons vs hasard")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_series.png"), dpi=100)
print("-> diagnostic/poutre2_series.png")
