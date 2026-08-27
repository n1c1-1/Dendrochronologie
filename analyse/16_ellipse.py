"""Etape 5 : ajustement d'un modele ELLIPTIQUE des cernes.

Une coupe oblique a l'axe du tronc + une prise de vue oblique transforment
les cernes circulaires en ellipses concentriques. On cherche donc la
transformation affine (centre cx,cy ; anisotropie k ; direction phi) qui
rend les cernes circulaires, en maximisant le contraste du profil radial
moyen — c'est-a-dire la nettete des cernes une fois empiles.
"""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))

SECT = (-132.0, -6.0)
NTH  = 253                                    # 0.5 deg : suffisant pour l'ajustement
DEG  = np.linspace(SECT[0], SECT[1], NTH)
TH   = np.radians(DEG)
RHO  = np.arange(150.0, 2600.0, 2.0)          # zone sure (evite moelle et bords)
COS, SIN = np.cos(TH), np.sin(TH)

def sample(cx, cy, k, phi):
    """echantillonne l'image le long des rayons 'corriges' par l'affinite."""
    c, s = np.cos(phi), np.sin(phi)
    ex, ey = np.exp(k), np.exp(-k)
    # direction unitaire tournee, dilatee, puis retournee
    ux = COS*c + SIN*s; uy = -COS*s + SIN*c        # R(-phi) u
    ux, uy = ux*ex, uy*ey                           # dilatation anisotrope
    vx = ux*c - uy*s;  vy = ux*s + uy*c             # R(phi)
    X = cx + RHO[:, None]*vx[None, :]
    Y = cy + RHO[:, None]*vy[None, :]
    V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
    V[(X < 1) | (X >= G.shape[1]-1) | (Y < 1) | (Y >= G.shape[0]-1)] = np.nan
    return V

def score(cx, cy, k, phi, sig=70):
    V = sample(cx, cy, k, phi)
    M = np.isfinite(V) & (V > 0.15)
    n = M.sum(axis=0)
    good = n > 0.75*len(RHO)
    if good.sum() < 0.4*NTH: return -1.0
    D = np.full_like(V, np.nan)
    idx = np.arange(len(RHO))
    for j in np.flatnonzero(good):
        c = V[:, j]; m = M[:, j]
        f = np.interp(idx, idx[m], c[m])
        D[:, j] = f - gaussian_filter1d(f, sig/2.0)     # pas de 2 px
    p = np.nanmean(D[:, good], axis=1)
    p = p[np.isfinite(p)]
    if len(p) < 500: return -1.0
    return float(p.std())

J = json.load(open(os.path.join(WORK, "pith.json")))
cx, cy = J["cx"], J["cy"]
print(f"depart : centre ({cx:.0f},{cy:.0f}), cercle parfait")
s0 = score(cx, cy, 0.0, 0.0)
print(f"score du cercle parfait : {s0:.5f}")

# ---------- 1. grille sur (k, phi) ----------
KS   = np.linspace(-0.40, 0.40, 33)
PHIS = np.linspace(0, np.pi, 25, endpoint=False)
best = (s0, cx, cy, 0.0, 0.0)
for k in KS:
    for ph in PHIS:
        s = score(cx, cy, k, ph)
        if s > best[0]: best = (s, cx, cy, k, ph)
print(f"apres grille (k,phi) : score {best[0]:.5f}  k={best[3]:+.3f} "
      f"(rapport {np.exp(2*best[3]):.2f})  phi={np.degrees(best[4]):.0f} deg"
      f"   -> {100*(best[0]/s0-1):+.0f} %")

# ---------- 2. raffinement conjoint centre + ellipse ----------
for it, (dc, dk, dp) in enumerate([(60, .06, .20), (25, .03, .10),
                                   (10, .015, .05), (4, .008, .025)]):
    improved = True
    while improved:
        improved = False
        S, CX_, CY_, K_, P_ = best
        for ddx, ddy, ddk, ddp in itertools.product((-dc, 0, dc), (-dc, 0, dc),
                                                    (-dk, 0, dk), (-dp, 0, dp)):
            if ddx == ddy == ddk == ddp == 0: continue
            cand = (CX_+ddx, CY_+ddy, K_+ddk, P_+ddp)
            s = score(*cand)
            if s > best[0]:
                best = (s, *cand); improved = True
    print(f"  passe {it+1}: score {best[0]:.5f}  centre ({best[1]:.0f},{best[2]:.0f}) "
          f"k={best[3]:+.3f} phi={np.degrees(best[4])%180:.0f} deg")

S, CX, CY, K, PHI = best
ratio = np.exp(2*K)
print(f"\nMODELE RETENU : centre ({CX:.0f},{CY:.0f})  "
      f"allongement {ratio:.2f} dans la direction {np.degrees(PHI)%180:.0f} deg")
print(f"gain de contraste vs cercle parfait : {100*(S/s0-1):+.0f} %")

json.dump({"cx": CX, "cy": CY, "k": K, "phi": PHI, "ratio": ratio,
           "score": S, "score_cercle": s0, "sect_fit": SECT},
          open(os.path.join(WORK, "ellipse.json"), "w"), indent=1)

# ---------- comparaison visuelle ----------
fig, ax = plt.subplots(2, 1, figsize=(18, 9))
for a, (k, ph, ttl) in zip(ax, [(0.0, 0.0, f"cercles parfaits (contraste {s0:.5f})"),
                                (K, PHI, f"ellipses ajustees (contraste {S:.5f}, "
                                         f"{100*(S/s0-1):+.0f}%)")]):
    V = sample(CX, CY, k, ph)
    M = np.isfinite(V) & (V > 0.15)
    D = np.full_like(V, np.nan); idx = np.arange(len(RHO))
    for j in range(NTH):
        if M[:, j].sum() < 0.75*len(RHO): continue
        f = np.interp(idx, idx[M[:, j]], V[M[:, j], j])
        D[:, j] = f - gaussian_filter1d(f, 35)
    v = np.nanpercentile(D, [2, 98])
    a.imshow(D, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
    a.set_title(ttl, fontweight="bold"); a.set_ylabel("rayon corrige (px)")
ax[1].set_xlabel("angle (deg)")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "ellipse.png"), dpi=100)
print("-> diagnostic/ellipse.png")
