"""Poutre 2 : serie issue du CHAINAGE (identite des cernes garantie) + datation."""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, gaussian_filter, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
G = np.load(os.path.join(WORK, "gray.npy"))
CX, CY = 3700.0, 4900.0

# ---------------- 1. chainage ----------------
SECT = (-170.0, -10.0); NTH = 161
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(200.0, 5200.0, 1.0); NR = len(RHO)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
P[(X < 1) | (X >= G.shape[1]-2) | (Y < 1) | (Y >= G.shape[0]-2)] = np.nan

sm = gaussian_filter(np.nan_to_num(P), (25, 2))
wood = np.isfinite(P) & (sm > 0.10) & (sm < 0.62)
outer = np.full(NTH, np.nan)
for j in range(NTH):
    w = wood[:, j]; k = NR-1
    while k > 600 and not w[k-150:k].all(): k -= 1
    if k > 600: outer[j] = RHO[k]
outer = gaussian_filter1d(np.where(np.isfinite(outer), outer, np.nanmedian(outer)), 4)

D = np.nan_to_num(P) - gaussian_filter1d(np.nan_to_num(P), 38.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 260, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 2.0, axis=0)
for j in range(NTH):
    Z[RHO > outer[j]-30, j] = np.nan
    Z[~wood[:, j], j] = np.nan

COLS = []
for j in range(NTH):
    z = Z[:, j]; m = np.isfinite(z)
    if m.sum() < 600: COLS.append(np.array([])); continue
    pk, _ = find_peaks(-np.where(m, z, 0.0), prominence=0.45, distance=16)
    COLS.append(RHO[pk[m[pk]]])

TOL, GAPMAX = 20.0, 6
def chain_from(j0, r0):
    ch = {j0: float(r0)}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr; cand = COLS[j]; hit = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= TOL:
                    new = float(cand[i]); slope = 0.5*slope + 0.5*(new-cur)*dr
                    cur = new; ch[j] = cur; gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > GAPMAX: break
                cur = pred
    return ch

REF = NTH//2
chains = []
for f in (0.5, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85):
    j0 = int(NTH*f)
    chains += [chain_from(j0, r) for r in COLS[j0]]
span = np.array([(max(c)-min(c)+1)/NTH for c in chains])
print(f"chaines : {len(chains)}")
for s in (0.7, 0.8, 0.85, 0.9, 0.95):
    print(f"   >= {100*s:.0f} % du secteur : {(span >= s).sum()}")

SPANMIN, FILLMIN = 0.85, 0.55
sel = [c for c, s in zip(chains, span) if s >= SPANMIN and len(c) >= FILLMIN*NTH]
def prof(c):
    js = np.array(sorted(c)); rs = np.array([c[k] for k in js])
    return np.interp(np.arange(NTH), js, rs)
PR = np.array([prof(c) for c in sel]) if sel else np.zeros((0, NTH))
print(f"chaines retenues : {len(PR)}")

# regroupement par rayon au niveau de la colonne de reference
vals = np.sort(PR[:, REF])
groups, cur = [], [vals[0]]
for v in vals[1:]:
    if v - cur[-1] < 14: cur.append(v)
    else: groups.append(cur); cur = [v]
groups.append(cur)
rr = np.array([np.mean(g) for g in groups])
w = np.diff(rr)
print(f"\n=== SERIE POUTRE 2 ===")
print(f"cernes : {len(rr)}   rayons {rr.min():.0f} a {rr.max():.0f} px")
print(f"largeurs : min {w.min():.0f} med {np.median(w):.0f} moy {w.mean():.0f} "
      f"max {w.max():.0f}  cv {w.std()/w.mean():.2f}")

# ---------------- 2. datation ----------------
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
print(f"\nreferentiel : {len(S)} series, {Y0}-{Y1}")

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 30: return np.nan
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

x = bp(w)
ts = np.full(NY, np.nan)
for o in range(NY-len(x)+1):
    seg = MASTER[o:o+len(x)]
    if np.isfinite(seg).sum() < 0.9*len(x): continue
    ts[o] = tval(x, seg)
if np.all(np.isnan(ts)):
    print("aucun recouvrement possible (serie trop longue pour le referentiel)")
else:
    best = int(np.nanargmax(ts)); tb = float(ts[best])
    mk = np.ones(NY, bool); mk[max(0, best-5):best+6] = False
    t2 = float(np.nanmax(np.where(mk, ts, np.nan)))
    fin = Y0+best+len(x)-1
    print(f"\n=== CROSS-DATING ===")
    print(f"  n = {len(x)} cernes")
    print(f"  meilleur t = {tb:.2f}  -> dernier cerne en {fin}, premier en {Y0+best}")
    print(f"  2e meilleur t = {t2:.2f}   marge = {tb-t2:.2f}")
    verdict = ("DATE FIABLE" if tb >= 5 and tb-t2 >= 2 else
               "date probable" if tb >= 5 else
               "piste faible" if tb >= 4 else "AUCUN SIGNAL")
    print(f"  -> {verdict}")
    order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1][:5]
    print("  top 5 :", ", ".join(f"{Y0+int(o)+len(x)-1} (t={ts[o]:.2f})" for o in order))

    fig, ax = plt.subplots(2, 1, figsize=(16, 8))
    ax[0].plot(rr[1:], w, "o-", ms=3, lw=1); ax[0].grid(alpha=.3)
    ax[0].set_xlabel("rayon (px)"); ax[0].set_ylabel("largeur (px)")
    ax[0].set_title(f"Poutre 2 — serie de {len(rr)} cernes issue du chainage",
                    fontweight="bold")
    ax[1].plot(YEARS[:len(ts)]+len(x)-1, ts, lw=.8)
    ax[1].axhline(5, color="#c1443c", ls="--"); ax[1].axhline(4, color="#e0a33a", ls=":")
    ax[1].plot(fin, tb, "o", color="#c1443c", ms=8)
    ax[1].set_xlabel("annee du dernier cerne"); ax[1].set_ylabel("t de Baillie-Pilcher")
    ax[1].grid(alpha=.3); ax[1].set_title("Cross-dating contre le referentiel du Lot")
    plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_datation.png"), dpi=100)
    print("-> diagnostic/poutre2_datation.png")

json.dump({"cx": CX, "cy": CY, "rings": rr.tolist(), "widths": w.tolist()},
          open(os.path.join(WORK, "serie_finale.json"), "w"), indent=1)
