"""RUN FINAL : DSC03731, echelle connue, detection contrainte, datation."""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
G = np.load(os.path.join(WORK, "gray_best.npy")); H, W = G.shape
PXMM = 30.0                       # 210 mm / ~6650 px et 180 mm / ~4960 px
print(f"echelle : {PXMM:.0f} px/mm  ->  cerne de chene 0.6-2.5 mm = "
      f"{0.6*PXMM:.0f}-{2.5*PXMM:.0f} px")

# ---------- moelle ----------
def score(cx, cy, a0=-172, a1=-8, na=83, rmax=2600):
    r = np.arange(200.0, rmax, 2.0); acc = []
    for t in np.radians(np.linspace(a0, a1, na)):
        X = cx + r*np.cos(t); Y = cy + r*np.sin(t)
        if X.min() < 2 or X.max() > W-3 or Y.min() < 2 or Y.max() > H-3: continue
        v = map_coordinates(G, [Y, X], order=1)
        acc.append(v - gaussian_filter1d(v, 22.0))
    if len(acc) < na*0.6: return -1.0
    return float(np.mean(acc, axis=0).std())

CX, CY = 4085.0, 4798.0
best = (score(CX, CY), CX, CY)
for step in (120, 50, 20, 8):
    imp = True
    while imp:
        imp = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == dy == 0: continue
                s = score(best[1]+dx, best[2]+dy)
                if s > best[0]: best = (s, best[1]+dx, best[2]+dy); imp = True
_, CX, CY = best
print(f"moelle : ({CX:.0f}, {CY:.0f})  score {best[0]:.5f}")

# ---------- polaire ----------
SECT = (-172.0, -8.0); NTH = 165
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(150.0, 5000.0, 1.0); NR = len(RHO)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
inside = (X > 2) & (X < W-3) & (Y > 2) & (Y < H-3)
P = np.where(inside, map_coordinates(G, [np.clip(Y, 0, H-1), np.clip(X, 0, W-1)],
                                     order=1), np.nan)
# bord : chute durable du contraste local (le fond est lisse)
hp = np.nan_to_num(P) - gaussian_filter1d(np.nan_to_num(P), 25.0, axis=0)
loc = np.sqrt(uniform_filter1d(hp*hp, 160, axis=0))
ref = np.nanmedian(loc[300:1500], axis=0)
outer = np.full(NTH, np.nan)
for j in range(NTH):
    k = NR-1
    while k > 700 and not (loc[k-200:k, j] < 0.45*ref[j]).all(): k -= 1
    outer[j] = RHO[k] if k > 700 else np.nan
outer = gaussian_filter1d(np.where(np.isfinite(outer), outer, np.nanmedian(outer)), 6)
print(f"bord : {outer.min():.0f}-{outer.max():.0f} px "
      f"({outer.min()/PXMM:.0f}-{outer.max()/PXMM:.0f} mm)")

rms = np.sqrt(uniform_filter1d(hp*hp, 200, axis=0)+1e-12)
Z = gaussian_filter1d(hp/np.maximum(rms, rms.mean()*0.3), 2.0, axis=0)
for j in range(NTH):
    Z[RHO > outer[j]-20, j] = np.nan
    Z[~inside[:, j], j] = np.nan

# ---------- detection contrainte physiquement ----------
DMIN = int(2.0*PXMM)   # lecture visuelle a 90 px/mm : cernes de ~3.5 mm
def cols(sign, prom):
    out = []
    for j in range(NTH):
        z = sign*Z[:, j]; m = np.isfinite(z)
        if m.sum() < 700: out.append(np.array([])); continue
        pk, _ = find_peaks(np.where(m, z, -9), prominence=prom, distance=DMIN)
        out.append(RHO[pk[m[pk]]])
    return out

def chain(C, j0, r0, tol=18.0, gapmax=5):
    ch = {j0: float(r0)}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr; cd = C[j]; hit = False
            if len(cd):
                d = np.abs(cd-pred); i = int(np.argmin(d))
                if d[i] <= tol:
                    nv = float(cd[i]); slope = 0.55*slope+0.45*(nv-cur)*dr
                    cur = nv; ch[j] = cur; gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > gapmax: break
                cur = pred
    return ch

def rings(C, spanmin=0.88):
    ch = []
    for f in (0.5, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75):
        j0 = int(NTH*f); ch += [chain(C, j0, r) for r in C[j0]]
    sp = np.array([(max(c)-min(c)+1)/NTH for c in ch])
    sel = [c for c, s in zip(ch, sp) if s >= spanmin and len(c) >= 0.7*NTH]
    if len(sel) < 12: return None
    PR = np.array([np.interp(np.arange(NTH), np.array(sorted(c)),
                             [c[k] for k in sorted(c)]) for c in sel])
    PR = PR[np.argsort(PR.mean(axis=1))]
    grp, cur = [], [0]
    for i in range(1, len(PR)):
        if np.mean(np.abs(PR[i]-PR[cur[-1]])) < 0.35*DMIN: cur.append(i)
        else: grp.append(cur); cur = [i]
    grp.append(cur)
    R = np.array([PR[gg].mean(axis=0) for gg in grp])
    return R[np.argsort(R.mean(axis=1))]

print(f"\n{'pol':>7}{'prom':>6}{'cernes':>8}{'larg.med':>10}{'mm':>7}{'trou max':>10}{'  plausible'}")
CAND = []
for sign, lab in ((1, "clair"), (-1, "sombre")):
    for prom in (0.3, 0.5, 0.7, 0.9, 1.1):
        R = rings(cols(sign, prom))
        if R is None: continue
        rr = np.sort(R.mean(axis=1)); w = np.diff(rr)
        med = np.median(w); ok = 2.3*PXMM <= med <= 5.5*PXMM and len(rr) >= 25
        print(f"{lab:>7}{prom:>6.1f}{len(rr):>8}{med:>10.0f}{med/PXMM:>7.2f}"
              f"{w.max():>10.0f}{'   OUI' if ok else ''}")
        if ok: CAND.append((len(rr), R, sign, prom))
if not CAND:
    print("\naucune configuration physiquement plausible"); raise SystemExit
ncer, R, sign, prom = max(CAND, key=lambda c: c[0])
print(f"\nRETENU : {ncer} cernes, polarite {'clair' if sign>0 else 'sombre'}, prom {prom}")

# ---------- referentiel ----------
def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {}
        for k in ("ESP", "LON", "ORI"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m: rec[k] = m.group(1)
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        out.append(rec)
    return out
S = []
for f in sorted(glob.glob(os.path.join(D46, "*.txt"))): S += parse(f)
S = [s for s in S if s.get("vals") and s.get("ESP") == "QU" and s.get("ORI")
     and len(s["vals"]) == int(s.get("LON", -1)) and min(s["vals"]) > 0]
Y0 = min(int(s["ORI"]) for s in S); Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1; YEARS = np.arange(Y0, Y1+1)
def bp(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))
M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = bp(s["vals"]); M[a:a+len(b), j] = b
with np.errstate(invalid="ignore"):
    MASTER = np.nanmean(M, axis=1)
MASTER[np.isfinite(M).sum(axis=1) < 3] = np.nan

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 30: return np.nan
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def date(w):
    x = bp(w); ts = np.full(NY, np.nan)
    for o in range(NY-len(x)+1):
        seg = MASTER[o:o+len(x)]
        if np.isfinite(seg).sum() < 0.9*len(x): continue
        ts[o] = tval(x, seg)
    if np.all(np.isnan(ts)): return None
    b = int(np.nanargmax(ts)); tb = float(ts[b])
    mk = np.ones(NY, bool); mk[max(0, b-5):b+6] = False
    return Y0+b, Y0+b+len(x)-1, tb, tb-float(np.nanmax(np.where(mk, ts, np.nan))), ts

print(f"\n=== DATATION ({len(S)} series chene du Lot, {Y0}-{Y1}) ===")
print(f"{'angle':>7}{'n':>5}{'t':>8}{'debut':>7}{'fin':>7}{'marge':>8}   verdict")
RES = []
for f in (0.15, 0.28, 0.4, 0.5, 0.6, 0.72, 0.85):
    j = int(NTH*f); rr = np.sort(R[:, j]); w = np.diff(rr)
    r = date(w)
    if r is None: continue
    d0, d1, tb, mg, ts = r
    v = ("FIABLE" if tb >= 5 and mg >= 2 else "probable" if tb >= 5
         else "piste" if tb >= 4 else "rien")
    print(f"{DEG[j]:>7.0f}{len(w):>5}{tb:>8.2f}{d0:>7}{d1:>7}{mg:>8.2f}   {v}")
    RES.append((tb, DEG[j], d0, d1, mg, ts, rr, w))
if not RES:
    print("aucun resultat"); raise SystemExit
RES.sort(reverse=True)
tb, ang, d0, d1, mg, ts, rr, w = RES[0]
print(f"\nMEILLEUR : {tb:.2f} a l'angle {ang:.0f} deg -> {d0}-{d1}, marge {mg:.2f}")
order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1][:6]
print("  top 6 :", ", ".join(f"{Y0+int(o)+len(w)-1} (t={ts[o]:.2f})" for o in order))
from collections import Counter
fins = [r[3] for r in RES if r[0] >= 3.5]
if len(fins) > 1:
    print("  fins proposees (t>=3.5) :", sorted(fins))
    acc = [f"{y} x{n}" for y, n in Counter(fins).most_common() if n > 1]
    print("  accords entre angles :", acc or "aucun")
json.dump({"cx": CX, "cy": CY, "pxmm": PXMM, "n": len(rr), "t": tb,
           "debut": int(d0), "fin": int(d1), "marge": mg,
           "rings_px": rr.tolist(), "widths_px": w.tolist(),
           "widths_mm": (w/PXMM).tolist()},
          open(os.path.join(WORK, "datation_finale.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 9))
ax[0].plot(np.arange(1, len(w)+1), w/PXMM, "o-", ms=3, lw=1); ax[0].grid(alpha=.3)
ax[0].set_xlabel("nÂ° de cerne depuis la moelle"); ax[0].set_ylabel("largeur (mm)")
ax[0].set_title(f"Poutre 2 â€” {len(rr)} cernes, largeur mediane "
                f"{np.median(w)/PXMM:.2f} mm", fontweight="bold")
ax[1].plot(YEARS[:len(ts)]+len(w)-1, ts, lw=.8, color="#3b6ea5")
ax[1].axhline(5, color="#4a8c5f", ls="--", lw=1.5, label="t=5 (fiable)")
ax[1].axhline(4.09, color="#c1443c", ls="--", lw=1.5, label="90e c. du hasard")
ax[1].plot(d1, tb, "o", color="#c1443c", ms=9)
ax[1].legend(); ax[1].grid(alpha=.3)
ax[1].set_xlabel("annee du dernier cerne"); ax[1].set_ylabel("t de Baillie-Pilcher")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "datation_finale.png"), dpi=110)
print("-> diagnostic/datation_finale.png")


