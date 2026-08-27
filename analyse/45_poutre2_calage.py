"""Poutre 2 : calage de la detection sur le nombre de cernes du chainage."""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy")); H, W = G.shape
rng = np.random.default_rng(4)
ST = 0.5
CX, CY = 3700.0, 4900.0
ANGLES = [-158, -142, -126, -110, -94, -78, -62, -46, -30]

def strip(ang, r0, r1, hw=40):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, ST); off = np.arange(-hw, hw+1, 1.)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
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

def outer_r(ang):
    r, V = strip(ang, 150, 5200, hw=20)
    lum = gaussian_filter1d(np.nan_to_num(np.nanmean(V, axis=1)), 30/ST)
    ref = np.nanmedian(lum[:int(1500/ST)]); k = len(r)-1
    while k > int(700/ST) and not (lum[k-int(100/ST):k] < 0.45*ref).all(): k -= 1
    return r[k] if k > int(700/ST) else r[-1]

print("preparation des profils...")
PROF = {}
for a in ANGLES:
    ro = outer_r(a)
    if ro < 1200: continue
    r, V = strip(a, 200, ro-40)
    PROF[a] = (r, stack(V), ro)
print(f"{len(PROF)} rayons, r_ext {min(v[2] for v in PROF.values()):.0f}"
      f"-{max(v[2] for v in PROF.values()):.0f} px")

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

def measure(prom, dmin, sm):
    S = {}
    for a, (r, p, ro) in PROF.items():
        rms = np.sqrt(uniform_filter1d(p*p, int(260/ST))+1e-12)
        z = gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), sm/ST)
        m, _ = find_peaks(-z, prominence=prom, distance=int(dmin/ST))
        if len(m) >= 30: S[a] = r[m]
    return S

def chance(ns, ntrial=300):
    sim = []
    for _ in range(ntrial):
        a, b = rng.choice(ns), rng.choice(ns)
        x = bpi(np.exp(rng.normal(0, .4, a))*100)
        y = bpi(np.exp(rng.normal(0, .4, b))*100)
        c = maxcorr(x, y)
        if c > -2: sim.append(c)
    return np.array(sim)

print(f"\n{'prom':>6}{'dmin':>6}{'liss':>6}{'cernes':>14}{'larg.moy':>10}"
      f"{'r med':>8}{'hasard':>8}{'ecart':>8}")
BEST = None
for prom in (0.45, 0.60, 0.80, 1.00):
    for dmin in (18, 24, 30, 36):
        for sm in (2.0, 3.5):
            S = measure(prom, dmin, sm)
            if len(S) < 5: continue
            ns = [len(v) for v in S.values()]
            B = {a: bpi(np.diff(v)) for a, v in S.items()}
            B = {k: v for k, v in B.items() if v is not None}
            rs = [maxcorr(B[a], B[b]) for a, b in itertools.combinations(B, 2)]
            rs = [x for x in rs if x > -2]
            if len(rs) < 5: continue
            med = float(np.median(rs))
            sim = chance([n-1 for n in ns], 150)
            ch = float(np.median(sim))
            wm = float(np.mean([np.mean(np.diff(v)) for v in S.values()]))
            flag = ""
            if 70 <= np.median(ns) <= 115 and (BEST is None or med-ch > BEST[0]):
                BEST = (med-ch, prom, dmin, sm, S, med, ch); flag = "  <--"
            print(f"{prom:>6.2f}{dmin:>6}{sm:>6.1f}{f'{min(ns)}-{max(ns)}':>14}"
                  f"{wm:>10.1f}{med:>8.3f}{ch:>8.3f}{med-ch:>+8.3f}{flag}")

if BEST:
    d, prom, dmin, sm, S, med, ch = BEST
    print(f"\nRETENU : prominence {prom}, distance {dmin} px, lissage {sm}")
    print(f"  cernes par rayon : {[len(v) for v in S.values()]}")
    print(f"  correlation {med:.3f} vs hasard {ch:.3f}  -> ecart {d:+.3f}")
    json.dump({"cx": CX, "cy": CY, "prom": prom, "dmin": dmin, "sm": sm,
               "series": {str(k): v.tolist() for k, v in S.items()},
               "corr": med, "chance": ch},
              open(os.path.join(WORK, "series2c.json"), "w"), indent=1)
    print("-> travail2/series2c.json")
else:
    print("\naucune configuration plausible")
