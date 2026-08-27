"""Orientation des cernes a LEUR echelle (periode ~43 px), pas a celle
des rayons ligneux (2-5 px) ni des stries de scie.

Test de validite : la normale aux cernes doit pointer vers la moelle.
On mesure l'ecart angulaire entre la normale estimee et la direction
radiale. S'il est petit, on tient enfin les cernes.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX0, CY0 = J["cx"], J["cy"]

F = 2
g = G[::F, ::F].astype(np.float32)
H, W = g.shape
PER = 43.0/F                      # periode des cernes dans l'image reduite

def orient(sig1, sig2, win):
    bp = gaussian_filter(g, sig1) - gaussian_filter(g, sig2)
    Ix = gaussian_filter(bp, 1.2, order=(0, 1))
    Iy = gaussian_filter(bp, 1.2, order=(1, 0))
    Jxx = gaussian_filter(Ix*Ix, win); Jyy = gaussian_filter(Iy*Iy, win)
    Jxy = gaussian_filter(Ix*Iy, win)
    tr = Jxx+Jyy
    disc = np.sqrt(np.maximum((Jxx-Jyy)**2 + 4*Jxy*Jxy, 0))
    coh = np.where(tr > 1e-12, disc/np.maximum(tr, 1e-12), 0)
    l1 = 0.5*(tr+disc)
    nx = Jxy; ny = l1-Jxx
    nn = np.hypot(nx, ny); nn[nn < 1e-12] = 1
    return nx/nn, ny/nn, coh, l1

# grille de test dans la zone exploitable
ys, xs = np.mgrid[0:H:5, 0:W:5]; ys = ys.ravel(); xs = xs.ravel()
px, py = xs*F, ys*F
rad = np.hypot(px-CX0, py-CY0); ang = np.degrees(np.arctan2(py-CY0, px-CX0))
lum = gaussian_filter(g, 10)[ys, xs]
zone = (lum > 0.30) & (rad > 400) & (rad < 2600) & (ang > -130) & (ang < -20)
print(f"points de test : {zone.sum()}")

# direction radiale attendue
ux = (px-CX0)/np.maximum(rad, 1); uy = (py-CY0)/np.maximum(rad, 1)

print(f"\n{'echelle (sig1,sig2)':<22}{'cible':<18}{'|ecart| median':>15}"
      f"{'% a moins de 20 deg':>21}")
CONFIGS = [
    (1.0,  4.0, 12.0, "rayons ligneux (2-8 px)"),
    (2.0,  8.0, 14.0, "fin (4-16 px)"),
    (4.0, 16.0, 18.0, "ancienne config"),
    (PER/6, PER/2,  PER*0.7, "CERNES (~43 px)"),
    (PER/5, PER/1.6, PER*0.9, "cernes, plus large"),
    (PER/4, PER/1.3, PER*1.1, "cernes, tres large"),
]
best = None
for s1, s2, win, lab in CONFIGS:
    nx, ny, coh, l1 = orient(s1, s2, win)
    n_x = nx[ys[zone], xs[zone]]; n_y = ny[ys[zone], xs[zone]]
    c = coh[ys[zone], xs[zone]]
    # angle entre la normale (non orientee) et la direction radiale
    dot = np.abs(n_x*ux[zone] + n_y*uy[zone])
    dev = np.degrees(np.arccos(np.clip(dot, 0, 1)))
    sel = c > np.percentile(c, 50)
    med = np.median(dev[sel]); frac = 100*(dev[sel] < 20).mean()
    print(f"({s1:.1f},{s2:.1f}) w={win:.0f}".ljust(22) + f"{lab:<18}"
          f"{med:>13.1f} deg{frac:>19.0f} %")
    if best is None or med < best[0]:
        best = (med, s1, s2, win, lab, nx, ny, coh)

med, s1, s2, win, lab, NX, NY, COH = best
print(f"\n-> meilleure echelle : {lab}  (ecart median {med:.1f} deg)")
print("   (45 deg = aleatoire ; < 20 deg = on suit bien les cernes)")

np.save(os.path.join(WORK, "orient_nx.npy"), NX.astype(np.float32))
np.save(os.path.join(WORK, "orient_ny.npy"), NY.astype(np.float32))
np.save(os.path.join(WORK, "orient_coh.npy"), COH.astype(np.float32))
json.dump({"F": F, "sig1": s1, "sig2": s2, "win": win, "dev_med": float(med)},
          open(os.path.join(WORK, "orient.json"), "w"), indent=1)

# figure de controle
fig, ax = plt.subplots(1, 2, figsize=(19, 7))
ax[0].imshow(G[::8, ::8], cmap="gray", extent=[0, G.shape[1], G.shape[0], 0])
q = np.flatnonzero(zone)
rng = np.random.default_rng(0); q = rng.choice(q, size=min(900, len(q)), replace=False)
ax[0].quiver(px[q], py[q], NX[ys[q], xs[q]]*170, NY[ys[q], xs[q]]*170,
             color="#00e5ff", angles="xy", scale_units="xy", scale=1,
             width=.0018, alpha=.8)
ax[0].quiver(px[q], py[q], ux[q]*170, uy[q]*170, color="#ffd60a",
             angles="xy", scale_units="xy", scale=1, width=.0012, alpha=.6)
ax[0].plot(CX0, CY0, "o", ms=12, mfc="none", mec="#ff3b30", mew=3)
ax[0].set_title(f"cyan = normale mesuree aux cernes | jaune = direction radiale\n"
                f"echelle : {lab}", fontweight="bold")
dot = np.abs(NX[ys[zone], xs[zone]]*ux[zone] + NY[ys[zone], xs[zone]]*uy[zone])
dev = np.degrees(np.arccos(np.clip(dot, 0, 1)))
ax[1].hist(dev, bins=45, color="#3b6ea5")
ax[1].axvline(45, color="#c1443c", ls="--", label="niveau aleatoire (45 deg)")
ax[1].axvline(np.median(dev), color="#4a8c5f", lw=2,
              label=f"median {np.median(dev):.1f} deg")
ax[1].legend(); ax[1].set_xlabel("ecart normale / rayon (deg)")
ax[1].set_title("Distribution de l'ecart", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "orientation_echelle.png"), dpi=100)
print("-> diagnostic/orientation_echelle.png")
