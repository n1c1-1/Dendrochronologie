"""Etape 9 : vrai centre des cernes par orientation locale.

Un cerne est localement perpendiculaire au rayon. Si n(P) est la normale
locale aux bandes et t(P) la tangente, alors pour le centre C :
        (P - C) . t(P) = 0
C'est lineaire en C : on l'obtient par moindres carres sur des milliers de
points, ponderes par la coherence locale.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, map_coordinates, gaussian_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX0, CY0 = J["cx"], J["cy"]

F = 2                                     # sous-echantillonnage
g = G[::F, ::F].astype(np.float32)
H, W = g.shape
print("analyse d'orientation sur", g.shape)

# passe-bande centre sur l'echelle des cernes (~43 px -> ~21 px apres /2)
S1, S2 = 4.0, 16.0
bp = gaussian_filter(g, S1) - gaussian_filter(g, S2)

# tenseur de structure
Ix = gaussian_filter(bp, 1.0, order=(0, 1))
Iy = gaussian_filter(bp, 1.0, order=(1, 0))
WIN = 18.0
Jxx = gaussian_filter(Ix*Ix, WIN); Jyy = gaussian_filter(Iy*Iy, WIN)
Jxy = gaussian_filter(Ix*Iy, WIN)
tr = Jxx + Jyy
det_ = Jxx*Jyy - Jxy*Jxy
disc = np.sqrt(np.maximum((Jxx-Jyy)**2 + 4*Jxy*Jxy, 0))
l1 = 0.5*(tr + disc); l2 = 0.5*(tr - disc)
coh = np.where(tr > 1e-12, disc/np.maximum(tr, 1e-12), 0.0)
# vecteur propre principal (direction du gradient) = normale aux bandes
nx = Jxy; ny = l1 - Jxx
nrm = np.hypot(nx, ny); nrm[nrm < 1e-12] = 1
nx, ny = nx/nrm, ny/nrm

# points candidats : bien contrastes, coherents, sur le bois eclaire
ys, xs = np.mgrid[0:H:6, 0:W:6]
ys = ys.ravel(); xs = xs.ravel()
lum = gaussian_filter(g, 8)[ys, xs]
c   = coh[ys, xs]
e   = l1[ys, xs]
px, py = xs*F, ys*F
rad = np.hypot(px-CX0, py-CY0)
ang = np.degrees(np.arctan2(py-CY0, px-CX0))

sel = (lum > 0.35) & (c > 0.55) & (e > np.percentile(e, 70)) \
      & (rad > 300) & (rad < 2900) & (ang > -145) & (ang < -10)
print(f"points retenus : {sel.sum()} / {len(xs)}")

P  = np.stack([px[sel], py[sel]], 1).astype(float)
N  = np.stack([nx[ys[sel], xs[sel]], ny[ys[sel], xs[sel]]], 1)
T  = np.stack([-N[:, 1], N[:, 0]], 1)          # tangente
Wt = c[sel]

def solve(P, T, w):
    A = T * w[:, None]
    b = (T*P).sum(1) * w
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    return sol

C = solve(P, T, Wt)
# reponderation robuste (IRLS) : les stries de tronconneuse sont des aberrants
for _ in range(6):
    res = np.abs(((P - C)*T).sum(1))
    s = 1.4826*np.median(res) + 1e-6
    w2 = Wt / (1.0 + (res/(2.5*s))**2)
    C = solve(P, T, w2)
    inl = (res < 2.5*s).mean()
print(f"centre par orientation : ({C[0]:.0f}, {C[1]:.0f})")
print(f"  ecart a la moelle visuelle ({CX0:.0f},{CY0:.0f}) : "
      f"{np.hypot(C[0]-CX0, C[1]-CY0):.0f} px   (inliers {100*inl:.0f} %)")

# ---------- verification objective : contraste du profil radial moyen ----------
def contrast_at(cx, cy, a0=-135, a1=-15, na=241, rmax=2600):
    r = np.arange(200.0, rmax, 2.0)
    th = np.radians(np.linspace(a0, a1, na))
    acc = []
    for t in th:
        X = cx + r*np.cos(t); Y = cy + r*np.sin(t)
        v = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
        m = np.isfinite(v) & (v > 0.15)
        if m.sum() < len(r)*0.8: continue
        f = np.interp(np.arange(len(r)), np.flatnonzero(m), v[m])
        acc.append(f - gaussian_filter1d(f, 22))
    if len(acc) < na*0.4: return 0.0
    return float(np.nanmean(np.array(acc), axis=0).std())

c_pith = contrast_at(CX0, CY0)
c_new  = contrast_at(C[0], C[1])
print(f"\ncontraste du profil empile : moelle {c_pith:.5f}  |  "
      f"centre-orientation {c_new:.5f}   ({100*(c_new/c_pith-1):+.0f} %)")

# petit balayage local autour du meilleur des deux
base = C if c_new >= c_pith else np.array([CX0, CY0])
best = (max(c_new, c_pith), base[0], base[1])
for step in (60, 25, 10):
    imp = True
    while imp:
        imp = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == dy == 0: continue
                s = contrast_at(best[1]+dx, best[2]+dy)
                if s > best[0]: best = (s, best[1]+dx, best[2]+dy); imp = True
    print(f"  pas {step:>3} -> ({best[1]:.0f},{best[2]:.0f})  contraste {best[0]:.5f}")

CXf, CYf = best[1], best[2]
print(f"\nCENTRE RETENU : ({CXf:.0f}, {CYf:.0f})  "
      f"gain vs moelle visuelle {100*(best[0]/c_pith-1):+.0f} %")
json.dump({"cx": float(CXf), "cy": float(CYf),
           "cx_orient": float(C[0]), "cy_orient": float(C[1]),
           "cx_pith": CX0, "cy_pith": CY0,
           "contraste": best[0], "contraste_pith": c_pith},
          open(os.path.join(WORK, "centre.json"), "w"), indent=1)

# figure : champ d'orientation
fig, ax = plt.subplots(figsize=(14, 9))
ax.imshow(G[::8, ::8], cmap="gray", extent=[0, G.shape[1], G.shape[0], 0])
q = np.random.default_rng(0).choice(len(P), size=min(1200, len(P)), replace=False)
ax.quiver(P[q, 0], P[q, 1], N[q, 0]*160, N[q, 1]*160, color="#00e5ff",
          angles="xy", scale_units="xy", scale=1, width=.0015, alpha=.75)
ax.plot(CX0, CY0, "o", ms=13, mfc="none", mec="#ff3b30", mew=3, label="moelle visuelle")
ax.plot(C[0], C[1], "s", ms=13, mfc="none", mec="#ffd60a", mew=3, label="centre par orientation")
ax.plot(CXf, CYf, "*", ms=22, color="#34c759", label="centre retenu")
ax.legend(loc="lower left"); ax.set_title("Normales locales aux cernes et centres estimes",
                                          fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "centre_orientation.png"), dpi=100)
print("-> diagnostic/centre_orientation.png")
