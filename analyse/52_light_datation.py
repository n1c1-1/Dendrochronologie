"""Serie de cernes par chainage sur la fusion 3 eclairages, puis datation."""
import os, json, glob, re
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
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json"))); CX, CY = J["cx"], J["cy"]

SECT = (-176.0, -4.0); NTH = 173            # 1 deg
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(180.0, 3900.0, 1.0); NR = len(RHO)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
P[(X < 1) | (X >= G.shape[1]-2) | (Y < 1) | (Y >= G.shape[0]-2)] = np.nan

# bord exterieur : chute de luminance vers le fond
lum = gaussian_filter(np.nan_to_num(P), (35, 3))
base = np.nanmedian(lum[:1200], axis=0)
outer = np.full(NTH, np.nan)
for j in range(NTH):
    k = NR-1
    while k > 900 and not (lum[k-180:k, j] < 0.5*base[j]).all(): k -= 1
    outer[j] = RHO[k] if k > 900 else RHO[-1]
outer = gaussian_filter1d(outer, 5)
print(f"bord exterieur : {outer.min():.0f} a {outer.max():.0f} px (med {np.median(outer):.0f})")

D = np.nan_to_num(P) - gaussian_filter1d(np.nan_to_num(P), 30.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 220, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 1.8, axis=0)
for j in range(NTH):
    Z[RHO > outer[j]-25, j] = np.nan

def build(sign, prom, dmin):
    COLS = []
    for j in range(NTH):
        z = sign*Z[:, j]; m = np.isfinite(z)
        if m.sum() < 700: COLS.append(np.array([])); continue
        pk, _ = find_peaks(np.where(m, z, -9), prominence=prom, distance=dmin)
        COLS.append(RHO[pk[m[pk]]])
    return COLS

def chain(COLS, j0, r0, tol=16.0, gapmax=5):
    ch = {j0: float(r0)}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr; cand = COLS[j]; hit = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= tol:
                    new = float(cand[i]); slope = 0.55*slope+0.45*(new-cur)*dr
                    cur = new; ch[j] = cur; gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > gapmax: break
                cur = pred
    return ch

def extract(COLS, spanmin=0.90, dedup=15.0):
    chains = []
    for f in (0.5, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8):
        j0 = int(NTH*f)
        chains += [chain(COLS, j0, r) for r in COLS[j0]]
    span = np.array([(max(c)-min(c)+1)/NTH for c in chains])
    sel = [c for c, s in zip(chains, span) if s >= spanmin and len(c) >= 0.75*NTH]
    if len(sel) < 20: return None, len(chains), (span >= spanmin).sum()
    PRf = np.array([np.interp(np.arange(NTH), np.array(sorted(c)),
                              np.array([c[k] for k in sorted(c)])) for c in sel])
    PRf = PRf[np.argsort(PRf.mean(axis=1))]
    groups, cur = [], [0]
    for i in range(1, len(PRf)):
        if np.mean(np.abs(PRf[i]-PRf[cur[-1]])) < dedup: cur.append(i)
        else: groups.append(cur); cur = [i]
    groups.append(cur)
    R = np.array([PRf[g].mean(axis=0) for g in groups])
    R = R[np.argsort(R.mean(axis=1))]
    return R, len(chains), (span >= spanmin).sum()

# cible physique : ~32 px/mm, cernes de chene 0.8 a 1.5 mm -> 25 a 48 px
print(f"\n{'polarite':>9}{'prom':>6}{'dmin':>6}{'chaines>=90%':>14}{'cernes':>8}"
      f"{'larg.med':>10}{'trou max':>10}")
CANDS = []
for sign, lab in ((1, "clair"), (-1, "sombre")):
    for prom in (0.6, 0.9, 1.2):
        for dmin in (22, 28, 34):
            COLS = build(sign, prom, dmin)
            R, nch, n90 = extract(COLS, dedup=0.55*dmin)
            if R is None: continue
            rr = np.sort(R.mean(axis=1)); w = np.diff(rr)
            print(f"{lab:>9}{prom:>6.2f}{dmin:>6}{n90:>14}{len(rr):>8}"
                  f"{np.median(w):>10.0f}{w.max():>10.0f}")
            CANDS.append((len(rr), w.max(), sign, prom, dmin, R))

# on privilegie : beaucoup de cernes ET pas de gros trou
CANDS = [c for c in CANDS if 70 <= c[0] <= 170]
if not CANDS:
    print("\naucune configuration exploitable"); raise SystemExit
best = min(CANDS, key=lambda c: (c[1], -c[0]))
ncer, gapmax, sign, prom, dmin, R = best
print(f"\nRETENU : polarite {'clair' if sign>0 else 'sombre'}, prom {prom}, "
      f"dmin {dmin} -> {ncer} cernes, trou max {gapmax:.0f} px")

# ---- referentiel ----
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

print(f"\n=== DATATION (referentiel du Lot, {len(S)} series chene) ===")
print(f"{'angle ref':>10}{'n':>5}{'t':>8}{'debut':>7}{'fin':>7}{'marge':>8}   verdict")
RES = []
for f in (0.12, 0.25, 0.38, 0.5, 0.62, 0.75, 0.88):
    j = int(NTH*f)
    rr = np.sort(R[:, j]); w = np.diff(rr)
    r = date(w)
    if r is None: continue
    d0, d1, tb, mg, ts = r
    v = ("FIABLE" if tb >= 5 and mg >= 2 else "probable" if tb >= 5
         else "piste" if tb >= 4 else "rien")
    print(f"{DEG[j]:>9.0f}{len(w):>5}{tb:>8.2f}{d0:>7}{d1:>7}{mg:>8.2f}   {v}")
    RES.append((tb, DEG[j], d0, d1, mg, ts, rr, w))

RES.sort(reverse=True)
tb, ang, d0, d1, mg, ts, rr, w = RES[0]
print(f"\nMEILLEUR : angle {ang:.0f} deg, t = {tb:.2f}, {d0}-{d1}, marge {mg:.2f}")
order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1][:6]
print("  top 6 :", ", ".join(f"{Y0+int(o)+len(w)-1} (t={ts[o]:.2f})" for o in order))
fins = [r[3] for r in RES if r[0] >= 4]
if fins:
    from collections import Counter
    print("  annees de fin proposees (t>=4) :", sorted(fins))
    print("  accords :", [f"{y} x{n}" for y, n in Counter(fins).most_common() if n > 1])

json.dump({"cx": CX, "cy": CY, "sign": int(sign), "prom": prom, "dmin": dmin,
           "angle": float(ang), "t": tb, "debut": int(d0), "fin": int(d1),
           "marge": mg, "rings": rr.tolist(), "widths": w.tolist()},
          open(os.path.join(WORK, "datation.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 9))
ax[0].plot(np.arange(1, len(w)+1), w, "o-", ms=3, lw=1); ax[0].grid(alpha=.3)
ax[0].set_xlabel("nÂ° de cerne depuis la moelle"); ax[0].set_ylabel("largeur (px)")
ax[0].set_title(f"Poutre 2 (fusion 3 eclairages) â€” {len(w)+1} cernes, angle {ang:.0f} deg",
                fontweight="bold")
ax[1].plot(YEARS[:len(ts)]+len(w)-1, ts, lw=.8, color="#3b6ea5")
ax[1].axhline(5, color="#4a8c5f", ls="--", lw=1.5, label="seuil t=5")
ax[1].axhline(4.09, color="#c1443c", ls="--", lw=1.5, label="90e c. du hasard")
ax[1].plot(d1, tb, "o", color="#c1443c", ms=9)
ax[1].annotate(f"{d1}\nt={tb:.2f}", (d1, tb), textcoords="offset points",
               xytext=(8, 8), fontweight="bold")
ax[1].legend(); ax[1].grid(alpha=.3)
ax[1].set_xlabel("annee du dernier cerne"); ax[1].set_ylabel("t de Baillie-Pilcher")
ax[1].set_title("Cross-dating contre le referentiel du Lot")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "light_datation.png"), dpi=110)
print("-> diagnostic/light_datation.png")

