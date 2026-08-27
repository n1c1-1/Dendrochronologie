"""Poutre 2 : moelle, deroule polaire, mesure multi-rayons, validation."""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
H, W = G.shape

# ---------- 1. affinage de la moelle ----------
def prof_set(cx, cy, a0=-170, a1=-10, na=161, rmax=2600, sig=60):
    r = np.arange(150.0, rmax, 2.0)
    th = np.radians(np.linspace(a0, a1, na))
    out = []
    for t in th:
        X = cx + r*np.cos(t); Y = cy + r*np.sin(t)
        v = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
        m = np.isfinite(v) & (v > 0.03)
        if m.sum() < len(r)*0.8: continue
        f = np.interp(np.arange(len(r)), np.flatnonzero(m), v[m])
        out.append(f - gaussian_filter1d(f, sig/2.0))
    return np.array(out) if out else None

def score(cx, cy):
    A = prof_set(cx, cy)
    if A is None or len(A) < 60: return -1.0
    return float(np.nanmean(A, axis=0).std())

CX, CY = 3820.0, 5070.0
best = (score(CX, CY), CX, CY)
print(f"depart ({CX:.0f},{CY:.0f}) score {best[0]:.5f}")
for step in (100, 40, 15, 6):
    imp = True
    while imp:
        imp = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == dy == 0: continue
                s = score(best[1]+dx, best[2]+dy)
                if s > best[0]: best = (s, best[1]+dx, best[2]+dy); imp = True
    print(f"  pas {step:>3} -> ({best[1]:.0f},{best[2]:.0f}) score {best[0]:.5f}")
_, CX, CY = best
print(f"MOELLE : ({CX:.0f}, {CY:.0f})")

# ---------- 2. deroule polaire de controle ----------
SECT = (-175.0, -5.0); NTH = 341
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(120.0, 3400.0, 1.0)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
D = P - gaussian_filter1d(np.nan_to_num(P), 40.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 280, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, np.nanmean(rms)*0.3), 2.0, axis=0)
Z[~np.isfinite(P)] = np.nan

fig, ax = plt.subplots(figsize=(18, 8))
v = np.nanpercentile(Z, [3, 97])
ax.imshow(Z, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
          extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
ax.set_xlabel("angle (deg)"); ax.set_ylabel("rayon (px)")
ax.set_title(f"Poutre 2 — deroule polaire autour de ({CX:.0f},{CY:.0f}). "
             f"Les cernes doivent etre HORIZONTAUX", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_polaire.png"), dpi=100)
print("-> diagnostic/poutre2_polaire.png")

# ---------- 3. mesure multi-rayons ----------
def strip(ang, r0, r1, hw=45, st=0.5):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, st); off = np.arange(-hw, hw+1, 1.)
    Xs = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Ys = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Ys, Xs], order=1, mode="constant", cval=np.nan)
    return r, V

def stack(V, st=0.5):
    hp = lambda v: v - gaussian_filter1d(np.nan_to_num(v), 40.0/st)
    cols = [hp(V[:, j]) for j in range(V.shape[1])]
    ref = cols[len(cols)//2]; MAX = int(40/st); acc = np.zeros(len(ref)); sh = []
    for c in cols:
        a_, b_ = np.nan_to_num(ref), np.nan_to_num(c); bb, bs = -2, 0
        for s in range(-MAX, MAX+1, 2):
            y = np.roll(b_, s)
            if a_.std() < 1e-9 or y.std() < 1e-9: continue
            rr = float(np.corrcoef(a_, y)[0, 1])
            if rr > bb: bb, bs = rr, s
        sh.append(bs*st); acc += np.roll(c, bs)
    return acc/V.shape[1], float(np.std(sh))

def detect(r, p, st=0.5, prom=0.40):
    rms = np.sqrt(uniform_filter1d(p*p, int(300/st))+1e-12)
    z = gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), 2.5/st*0.6)
    m, _ = find_peaks(-z, prominence=prom, distance=int(14/st))
    return r[m], z

def bpi(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

# limite exterieure par angle (chute de luminance)
def outer(ang):
    r, V = strip(ang, 150, 3600, hw=25)
    lum = gaussian_filter1d(np.nan_to_num(np.nanmean(V, axis=1)), 40)
    thr = np.nanpercentile(lum[:2000], 30)*0.55
    k = len(r)-1
    while k > 600 and not (lum[k-120:k] < thr).all(): k -= 1
    return r[k] if k > 600 else r[-1]

ANGLES = [-160, -145, -130, -115, -100, -85, -70, -55, -40, -25]
SER = {}
print(f"\n{'angle':>7}{'r_ext':>8}{'cernes':>8}{'larg.moy':>10}{'disp':>7}")
for a in ANGLES:
    ro = outer(a)
    if ro < 900: print(f"{a:>7}{ro:>8.0f}   trop court"); continue
    r, V = strip(a, 150, ro-30)
    p, disp = stack(V)
    rr, z = detect(r, p)
    if len(rr) < 20: print(f"{a:>7}{ro:>8.0f}{len(rr):>8}   trop peu"); continue
    SER[f"{a}"] = {"ang": a, "r": rr.tolist(), "w": np.diff(rr).tolist(),
                   "rext": float(ro)}
    print(f"{a:>7}{ro:>8.0f}{len(rr):>8}{np.mean(np.diff(rr)):>10.1f}{disp:>7.1f}")

# ---------- 4. validation : correlation inter-rayons ----------
names = list(SER); B = {k: bpi(SER[k]["w"]) for k in names}
rs = []
print(f"\n=== correlation inter-rayons (decalage libre) ===")
for a, b in itertools.combinations(names, 2):
    x, y = B[a], B[b]; bestc, bl = -2, 0
    for lag in range(-20, 21):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < 25 or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        c = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
        if c > bestc: bestc, bl = c, lag
    if bestc > -2: rs.append(bestc)
print(f"  {len(rs)} paires | mediane {np.median(rs):.2f} | max {max(rs):.2f}")
print(f"  (poutre 1 : 0.36 | hasard : 0.40 | vrais cernes : > 0.6)")
json.dump({"cx": CX, "cy": CY, "series": SER},
          open(os.path.join(WORK, "series2.json"), "w"), indent=1)
