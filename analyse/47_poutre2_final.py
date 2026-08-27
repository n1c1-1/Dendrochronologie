"""Poutre 2 : serie complete sur un rayon de reference, validee par chainage."""
import os, json, glob, re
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
    pk, _ = find_peaks(-np.where(m, z, 0.0), prominence=0.40, distance=16)
    COLS.append(RHO[pk[m[pk]]])

def chain_span(j0, r0, tol=20.0, gapmax=6):
    js = {j0}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr; cand = COLS[j]; hit = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= tol:
                    new = float(cand[i]); slope = 0.5*slope+0.5*(new-cur)*dr
                    cur = new; js.add(j); gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > gapmax: break
                cur = pred
    return (max(js)-min(js)+1)/NTH

# balayage du rayon de reference : on evite la fente radiale
CANDREF = []
for REF in range(8, NTH-8, 4):
    c = COLS[REF]
    if len(c) < 40: continue
    w = np.diff(np.sort(c))
    CANDREF.append((float(np.max(w)), REF, len(c)))
CANDREF.sort()
print('rayons de reference sans grand trou :',
      [(f'{DEG[r]:.0f}deg', n, f'trou{g:.0f}') for g, r, n in CANDREF[:6]])
REF = CANDREF[0][1]
cand = COLS[REF]
print(f"rayon de reference : {DEG[REF]:.0f} deg, {len(cand)} pics detectes")
spans = np.array([chain_span(REF, r) for r in cand])
print(f"  couverture des chaines : median {np.median(spans):.2f}")
for s in (0.5, 0.65, 0.8, 0.9):
    k = cand[spans >= s]
    if len(k) > 3:
        w = np.diff(k)
        print(f"  seuil {s:.2f} : {len(k):>3} cernes, larg. med {np.median(w):>5.0f} px, "
              f"trou max {w.max():>5.0f} px")

def bp(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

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
    return Y0+b+len(x)-1, tb, tb-float(np.nanmax(np.where(mk, ts, np.nan))), ts, len(x)

print(f"\n=== DATATION selon le seuil de validation par chainage ===")
print(f"{'seuil':>7}{'cernes':>8}{'t':>8}{'annee':>8}{'marge':>8}   verdict")
BEST = None
for s in (0.0, 0.35, 0.5, 0.65, 0.75, 0.85):
    k = np.sort(cand[spans >= s])
    if len(k) < 35: continue
    r = date(np.diff(k))
    if r is None: continue
    fin, tb, mg, ts, n = r
    v = ("FIABLE" if tb >= 5 and mg >= 2 else "probable" if tb >= 5
         else "piste" if tb >= 4 else "rien")
    print(f"{s:>7.2f}{n+1:>8}{tb:>8.2f}{fin:>8}{mg:>8.2f}   {v}")
    if BEST is None or tb > BEST[1]: BEST = (s, tb, fin, mg, ts, n, k)

if BEST:
    s, tb, fin, mg, ts, n, k = BEST
    print(f"\nMEILLEUR : seuil {s:.2f}, {n+1} cernes, t = {tb:.2f}, "
          f"dernier cerne {fin}, marge {mg:.2f}")
    order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1][:5]
    print("  top 5 :", ", ".join(f"{Y0+int(o)+n-1} (t={ts[o]:.2f})" for o in order))
    json.dump({"seuil": s, "rings": k.tolist(), "t": tb, "fin": int(fin), "marge": mg},
              open(os.path.join(WORK, "datation2.json"), "w"), indent=1)
    fig, ax = plt.subplots(2, 1, figsize=(16, 8))
    ax[0].plot(k[1:], np.diff(k), "o-", ms=3, lw=1); ax[0].grid(alpha=.3)
    ax[0].set_xlabel("rayon (px)"); ax[0].set_ylabel("largeur (px)")
    ax[0].set_title(f"Poutre 2 â€” {n+1} cernes valides par chainage (seuil {s:.2f})",
                    fontweight="bold")
    ax[1].plot(YEARS[:len(ts)]+n-1, ts, lw=.8)
    ax[1].axhline(5, color="#c1443c", ls="--"); ax[1].axhline(4, color="#e0a33a", ls=":")
    ax[1].plot(fin, tb, "o", color="#c1443c", ms=8)
    ax[1].set_xlabel("annee du dernier cerne"); ax[1].set_ylabel("t")
    ax[1].grid(alpha=.3); ax[1].set_title("Cross-dating contre le referentiel du Lot")
    plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_datation.png"), dpi=100)
    print("-> diagnostic/poutre2_datation.png")

