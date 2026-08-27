"""Poutre 2 : centre optimise sur la CORRELATION entre profils radiaux.

Objectif direct : si le centre est bon, les cernes tombent au meme rayon
quel que soit l'angle, donc les profils radiaux se correlent. C'est aussi
le critere qui servira ensuite a valider la mesure.
"""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
H, W = G.shape

ANG = np.array([-160., -145., -130., -115., -100., -85., -70., -55., -40., -25.])
RMAX = 3200.0

def profiles(cx, cy, rmax=RMAX):
    r = np.arange(200.0, rmax, 2.0)
    out = []
    for a in np.radians(ANG):
        X = cx + r*np.cos(a); Y = cy + r*np.sin(a)
        v = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
        bad = (X < 1) | (X >= W-2) | (Y < 1) | (Y >= H-2) | ~np.isfinite(v) | (v < 0.03)
        if bad.mean() > 0.15: out.append(None); continue
        f = np.interp(np.arange(len(r)), np.flatnonzero(~bad), v[~bad])
        d = f - gaussian_filter1d(f, 20.0)          # pas de 2 px -> sigma 40 px
        rms = np.sqrt(uniform_filter1d(d*d, 150)+1e-12)
        out.append(d/np.maximum(rms, rms.mean()*0.3))
    return r, out

def score(cx, cy):
    _, P = profiles(cx, cy)
    P = [p for p in P if p is not None]
    if len(P) < 6: return -1.0
    rs = [float(np.corrcoef(a, b)[0, 1]) for a, b in itertools.combinations(P, 2)]
    return float(np.median(rs))

CX, CY = 3800.0, 5050.0
best = (score(CX, CY), CX, CY)
print(f"depart ({CX:.0f},{CY:.0f}) : correlation mediane {best[0]:.3f}")
for step in (200, 80, 30, 12, 5):
    imp = True
    while imp:
        imp = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == dy == 0: continue
                s = score(best[1]+dx, best[2]+dy)
                if s > best[0]: best = (s, best[1]+dx, best[2]+dy); imp = True
    print(f"  pas {step:>3} -> ({best[1]:.0f},{best[2]:.0f})  r = {best[0]:.3f}")
sc, CX, CY = best
print(f"\nMOELLE OPTIMISEE : ({CX:.0f}, {CY:.0f})   correlation mediane {sc:.3f}")
print(f"  (poutre 1 : 0.36 = hasard | > 0.6 = vrais cernes concordants)")

r, P = profiles(CX, CY)
ok = [i for i, p in enumerate(P) if p is not None]
rs = {}
for i, j in itertools.combinations(ok, 2):
    rs[(ANG[i], ANG[j])] = float(np.corrcoef(P[i], P[j])[0, 1])
v = np.array(list(rs.values()))
print(f"  {len(v)} paires : min {v.min():.2f}  mediane {np.median(v):.2f}  max {v.max():.2f}")
print(f"  paires > 0.6 : {(v > 0.6).sum()}/{len(v)}")

json.dump({"cx": CX, "cy": CY, "corr": sc},
          open(os.path.join(WORK, "centre2.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(17, 9))
for i in ok:
    ax[0].plot(r, P[i] + 4*ok.index(i), lw=.8, label=f"{ANG[i]:.0f} deg")
ax[0].legend(ncol=5, fontsize=8); ax[0].set_xlabel("rayon (px)")
ax[0].set_title(f"Profils radiaux normalises, centre ({CX:.0f},{CY:.0f}) — "
                f"correlation mediane {sc:.2f}", fontweight="bold")
ax[0].set_yticks([])
M = np.full((len(ANG), len(ANG)), np.nan)
for (a, b), val in rs.items():
    i, j = list(ANG).index(a), list(ANG).index(b)
    M[i, j] = M[j, i] = val
im = ax[1].imshow(M, cmap="RdYlGn", vmin=0, vmax=1)
ax[1].set_xticks(range(len(ANG))); ax[1].set_xticklabels([f"{a:.0f}" for a in ANG])
ax[1].set_yticks(range(len(ANG))); ax[1].set_yticklabels([f"{a:.0f}" for a in ANG])
plt.colorbar(im, ax=ax[1]); ax[1].set_title("Correlation entre profils radiaux")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre2_centre.png"), dpi=100)
print("-> diagnostic/poutre2_centre.png")
