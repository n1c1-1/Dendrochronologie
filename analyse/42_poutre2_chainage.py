"""Poutre 2 : extraction des cernes par chainage sur le deroule polaire."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, gaussian_filter, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
CX, CY = 3771.0, 5464.0

SECT = (-172.0, -8.0); NTH = 165          # 1 deg
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(150.0, 5200.0, 1.0); NR = len(RHO)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
inside = (X > 1) & (X < G.shape[1]-2) & (Y > 1) & (Y < G.shape[0]-2)
P[~inside] = np.nan
print("polaire :", P.shape)

# ---- masque bois : le bois est plus clair que la table sombre ----
sm = gaussian_filter(np.nan_to_num(P, nan=0.0), (25, 2))
wood = np.isfinite(P) & (sm > 0.10)
# le telephone (tres clair, en bas a gauche) : exclu par sur-brillance
phone = gaussian_filter(np.nan_to_num(P, nan=0.0), (25, 2)) > 0.62
wood &= ~phone
outer = np.full(NTH, np.nan)
for j in range(NTH):
    w = wood[:, j]; k = NR-1
    while k > 500 and not w[k-150:k].all(): k -= 1
    if k > 500: outer[j] = RHO[k]
outer = gaussian_filter1d(np.where(np.isfinite(outer), outer,
                                   np.nanmedian(outer)), 4)
print(f"bord exterieur : {np.nanmin(outer):.0f} a {np.nanmax(outer):.0f} px "
      f"(median {np.nanmedian(outer):.0f})")

D = np.nan_to_num(P) - gaussian_filter1d(np.nan_to_num(P), 40.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 280, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 2.0, axis=0)
for j in range(NTH):
    Z[RHO > outer[j]-25, j] = np.nan
    Z[~wood[:, j], j] = np.nan

# ---- minima par colonne ----
COLS = []
for j in range(NTH):
    z = Z[:, j]; m = np.isfinite(z)
    if m.sum() < 500: COLS.append(np.array([])); continue
    zz = np.where(m, z, 0.0)
    pk, _ = find_peaks(-zz, prominence=0.45, distance=14)
    pk = pk[m[pk]]
    COLS.append(RHO[pk])
print(f"minima par colonne : median {np.median([len(c) for c in COLS]):.0f}")

# ---- chainage avec tolerance aux trous ----
TOL, GAPMAX = 22.0, 6
mid = NTH//2

def chain_from(j0, r0):
    ch = {j0: float(r0)}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr
            cand = COLS[j]
            hit = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= TOL:
                    new = float(cand[i])
                    slope = 0.5*slope + 0.5*(new-cur)*dr
                    cur = new; ch[j] = cur; gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > GAPMAX: break
                cur = pred
    return ch

chains = [chain_from(mid, r) for r in COLS[mid]]
for j0 in (int(NTH*0.25), int(NTH*0.75), int(NTH*0.10), int(NTH*0.90)):
    chains += [chain_from(j0, r) for r in COLS[j0]]

span = np.array([(max(c)-min(c)+1)/NTH for c in chains])
print(f"\nchaines : {len(chains)}")
for s in (0.3, 0.5, 0.7, 0.85, 0.95):
    print(f"  couvrant >= {100*s:>3.0f} % du secteur : {(span >= s).sum()}")

KEEP = 0.85
sel = [c for c, s in zip(chains, span) if s >= KEEP and len(c) >= 0.75*NTH]
print(f"chaines candidates : {len(sel)}")

# profil complet de chaque chaine (interpole sur toutes les colonnes)
def profile_of(c):
    js = np.array(sorted(c)); rs = np.array([c[k] for k in js])
    return np.interp(np.arange(NTH), js, rs)

PR = np.array([profile_of(c) for c in sel])

# regroupement : deux chaines sont le MEME cerne si elles restent proches
order = np.argsort(PR.mean(axis=1))
PR = PR[order]
groups, cur = [], [0]
for i in range(1, len(PR)):
    if np.mean(np.abs(PR[i]-PR[cur[-1]])) < 14:
        cur.append(i)
    else:
        groups.append(cur); cur = [i]
groups.append(cur)
RINGS = np.array([PR[g].mean(axis=0) for g in groups])     # (n_cernes, NTH)
print(f"-> {len(RINGS)} cernes distincts apres regroupement "
      f"(couverture >= {100*KEEP:.0f} %)")

# de vrais cernes sont EMBOITES : ils ne se croisent jamais.
# on trie au centre du secteur puis on elimine ce qui croise.
RINGS = RINGS[np.argsort(RINGS[:, mid])]
keep = np.ones(len(RINGS), bool)
changed = True
while changed:
    changed = False
    idx = np.flatnonzero(keep)
    for a, b in zip(idx[:-1], idx[1:]):
        viol = float(np.mean(RINGS[a] > RINGS[b]))
        if viol > 0.15:                       # se croisent sur >15 % du secteur
            # on ecarte celui qui est le plus irregulier
            ra = float(np.std(np.diff(RINGS[a])))
            rb = float(np.std(np.diff(RINGS[b])))
            keep[a if ra > rb else b] = False
            changed = True
            break
RINGS = RINGS[keep]
print(f"-> {len(RINGS)} cernes apres elimination des chaines secantes")

rr = np.sort(RINGS[:, mid])
w = np.diff(rr)
print(f"   rayons {rr.min():.0f} a {rr.max():.0f} px")
print(f"   largeurs : min {w.min():.0f} med {np.median(w):.0f} "
      f"moy {w.mean():.0f} max {w.max():.0f}  cv {w.std()/w.mean():.2f}")

# ---- validation : series extraites a plusieurs angles ----
def bpi(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

import itertools
COLTEST = [int(NTH*f) for f in (0.15, 0.35, 0.5, 0.65, 0.85)]
S = {}
for j in COLTEST:
    vals = np.sort(RINGS[:, j])
    if len(vals) > 25: S[f"{DEG[j]:.0f}"] = vals
print(f"\nseries par angle : " + ", ".join(f"{k}deg:{len(v)}" for k, v in S.items()))
rs = []
for a, b in itertools.combinations(S, 2):
    x, y = bpi(np.diff(S[a])), bpi(np.diff(S[b]))
    n = min(len(x), len(y))
    if n >= 25: rs.append(float(np.corrcoef(x[:n], y[:n])[0, 1]))
if rs:
    print(f"correlation entre angles : mediane {np.median(rs):.2f} "
          f"(elevee attendue : memes chaines)")

json.dump({"cx": CX, "cy": CY, "rings": rr.tolist(), "widths": w.tolist(),
           "n": len(rr), "series_par_angle": {k: v.tolist() for k, v in S.items()}},
          open(os.path.join(WORK, "chain2.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(18, 12),
                       gridspec_kw={"height_ratios": [2.4, 1]})
v = np.nanpercentile(Z, [3, 97])
ax[0].imshow(Z, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
for k in range(len(RINGS)):
    ax[0].plot(DEG, RINGS[k], lw=1.2, color='#00e5ff')
ax[0].plot(DEG, outer, "r-", lw=2)
ax[0].set_ylabel("rayon (px)"); ax[0].set_xlabel("angle (deg)")
ax[0].set_title(f"Poutre 2 â€” {len(RINGS)} cernes chaines sur le secteur", fontweight="bold")
ax[1].plot(rr[1:], w, "o-", ms=3, lw=1); ax[1].grid(alpha=.3)
ax[1].set_xlabel("rayon (px)"); ax[1].set_ylabel("largeur (px)")
ax[1].set_title("Largeurs de cernes")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_chainage.png"), dpi=100)
print("-> diagnostic/poutre2_chainage.png")


