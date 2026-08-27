"""Mesure le long de TRAJECTOIRES perpendiculaires aux cernes.

Au lieu de rayons droits (qui coupent les cernes en biais), on integre le
champ de normales : a chaque pas on avance dans la direction perpendiculaire
au cerne local. Aucune hypothese de cercle, d'ellipse ni de centre.

Garde-fou : on verifie qu'une echelle trop grossiere ne triche pas en
suivant simplement le gradient d'eclairage.
"""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX0, CY0 = J["cx"], J["cy"]
F = 2
g = G[::F, ::F].astype(np.float32)
H, W = g.shape

def orient(s1, s2, win):
    bp = gaussian_filter(g, s1) - gaussian_filter(g, s2)
    Ix = gaussian_filter(bp, 1.2, order=(0, 1)); Iy = gaussian_filter(bp, 1.2, order=(1, 0))
    Jxx = gaussian_filter(Ix*Ix, win); Jyy = gaussian_filter(Iy*Iy, win)
    Jxy = gaussian_filter(Ix*Iy, win)
    tr = Jxx+Jyy; disc = np.sqrt(np.maximum((Jxx-Jyy)**2+4*Jxy*Jxy, 0))
    coh = np.where(tr > 1e-12, disc/np.maximum(tr, 1e-12), 0)
    nx = Jxy; ny = 0.5*(tr+disc)-Jxx
    nn = np.hypot(nx, ny); nn[nn < 1e-12] = 1
    return nx/nn, ny/nn, coh, bp

ys, xs = np.mgrid[0:H:5, 0:W:5]; ys = ys.ravel(); xs = xs.ravel()
px, py = xs*F, ys*F
rad = np.hypot(px-CX0, py-CY0); ang = np.degrees(np.arctan2(py-CY0, px-CX0))
lum = gaussian_filter(g, 10)[ys, xs]
zone = (lum > 0.30) & (rad > 400) & (rad < 2600) & (ang > -130) & (ang < -20)
ux = (px-CX0)/np.maximum(rad, 1); uy = (py-CY0)/np.maximum(rad, 1)

print(f"{'(s1,s2,win) reduits':<24}{'ecart median':>14}{'energie cerne':>16}  garde-fou")
CAND = [(5.4, 16.5, 24), (7, 21, 30), (9, 27, 38), (12, 36, 48), (16, 48, 64)]
rows = []
for s1, s2, win in CAND:
    nx, ny, coh, bp = orient(s1, s2, win)
    d = np.abs(nx[ys[zone], xs[zone]]*ux[zone] + ny[ys[zone], xs[zone]]*uy[zone])
    dev = np.degrees(np.arccos(np.clip(d, 0, 1)))
    c = coh[ys[zone], xs[zone]]
    sel = c > np.percentile(c, 50)
    med = np.median(dev[sel])
    # garde-fou : part de l'energie du passe-bande dans la bande des cernes
    # (periode 30-70 px pleine resolution = 15-35 reduite)
    sp = np.abs(np.fft.rfft(bp[H//2, :] - bp[H//2, :].mean()))
    fr = np.fft.rfftfreq(bp.shape[1])
    band = (fr > 1/35) & (fr < 1/15)
    frac = sp[band].sum()/max(sp[1:].sum(), 1e-9)
    rows.append((med, frac, s1, s2, win))
    print(f"({s1},{s2},{win})".ljust(24) + f"{med:>12.1f} deg{100*frac:>14.0f} %"
          f"  {'OK' if frac > 0.18 else 'TROP GROSSIER'}")

valid = [r for r in rows if r[1] > 0.18]
med, frac, S1, S2, WIN = min(valid, key=lambda r: r[0]) if valid else rows[0]
print(f"\n-> echelle retenue ({S1},{S2},{WIN}) : ecart {med:.1f} deg, "
      f"energie cerne {100*frac:.0f} %")
NX, NY, COH, BP = orient(S1, S2, WIN)

# lissage du champ pour l'integration
NXs = gaussian_filter(NX*COH, 6); NYs = gaussian_filter(NY*COH, 6)
nn = np.hypot(NXs, NYs); nn[nn < 1e-12] = 1
NXs, NYs = NXs/nn, NYs/nn

LUM = gaussian_filter(g, 10)                 # calcule UNE FOIS

def bilin(fld, x, y):
    """interpolation bilineaire directe (map_coordinates est trop lent ici)"""
    u, v = x/F, y/F
    i, j = int(u), int(v)
    if i < 0 or j < 0 or i >= fld.shape[1]-1 or j >= fld.shape[0]-1: return 0.0
    du, dv = u-i, v-j
    return float((1-dv)*((1-du)*fld[j, i] + du*fld[j, i+1])
                 + dv*((1-du)*fld[j+1, i] + du*fld[j+1, i+1]))

def trace(a0_deg, step=2.0, nmax=2200):
    """part de la moelle dans la direction a0, suit la normale aux cernes"""
    t = np.radians(a0_deg)
    x, y = CX0 + 180*np.cos(t), CY0 + 180*np.sin(t)
    dirx, diry = np.cos(t), np.sin(t)
    pts = [(x, y)]
    for _ in range(nmax):
        vx, vy = bilin(NXs, x, y), bilin(NYs, x, y)
        if vx*dirx + vy*diry < 0: vx, vy = -vx, -vy      # garder le sens sortant
        # inertie : evite les demi-tours sur zone incoherente
        dirx, diry = 0.35*dirx + 0.65*vx, 0.35*diry + 0.65*vy
        m = np.hypot(dirx, diry)
        if m < 1e-9: break
        dirx, diry = dirx/m, diry/m
        x += step*dirx; y += step*diry
        if not (5 < x < G.shape[1]-5 and 5 < y < G.shape[0]-5): break
        if bilin(LUM, x, y) < 0.17: break
        pts.append((x, y))
    return np.array(pts)

def profile_along(P):
    v = map_coordinates(G, [P[:, 1], P[:, 0]], order=1, mode="nearest")
    s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(P, axis=0).T))])
    return s, v

def detect(s, v):
    d = v - gaussian_filter1d(v, 45.0/np.median(np.diff(s)))
    rms = np.sqrt(uniform_filter1d(d*d, 300) + 1e-12)
    z = gaussian_filter1d(d/np.maximum(rms, rms.mean()*0.3), 2.5)
    m, _ = find_peaks(-z, prominence=0.42, distance=int(17/np.median(np.diff(s))))
    return s[m], z

ANG0 = [-118, -108, -98, -88, -78, -68, -58, -48]
out = {}
print(f"\n{'depart':>8}{'longueur':>10}{'cernes':>8}{'larg.moy':>10}{'derive':>9}")
for a in ANG0:
    P = trace(a)
    if len(P) < 300: print(f"{a:>8}  trajectoire trop courte"); continue
    s, v = profile_along(P)
    rr, z = detect(s, v)
    fin = np.degrees(np.arctan2(P[-1, 1]-CY0, P[-1, 0]-CX0))
    out[f"T{a}"] = {"a0": a, "pts": P[::4].tolist(), "s_ring": rr.tolist(),
                    "widths": np.diff(rr).tolist(), "a_fin": float(fin)}
    print(f"{a:>8}{s[-1]:>10.0f}{len(rr):>8}"
          f"{np.mean(np.diff(rr)) if len(rr) > 1 else 0:>10.1f}{fin-a:>8.0f} deg")

def bp_i(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

names = [k for k in out if len(out[k]["widths"]) >= 30]
B = {k: bp_i(out[k]["widths"]) for k in names}
rs = []
print(f"\n=== correlation entre trajectoires (decalage libre) ===")
for a, b in itertools.combinations(names, 2):
    x, y = B[a], B[b]; best = -2; bl = 0
    for lag in range(-20, 21):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < 28 or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        c = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
        if c > best: best, bl = c, lag
    rs.append(best)
print(f"  paires : {' '.join(f'{r:+.2f}' for r in rs)}")
print(f"  MEDIANE {np.median(rs):.2f}   (rayons droits : 0.36 | hasard : 0.40 "
      f"| objectif : > 0.55)")
json.dump(out, open(os.path.join(WORK, "flowlines.json"), "w"))

fig, ax = plt.subplots(figsize=(14, 9))
ax.imshow(G[::6, ::6], cmap="gray", extent=[0, G.shape[1], G.shape[0], 0])
for k, d in out.items():
    P = np.array(d["pts"])
    ax.plot(P[:, 0], P[:, 1], lw=2)
ax.plot(CX0, CY0, "o", ms=12, mfc="none", mec="#ff3b30", mew=3)
ax.set_title("Trajectoires suivant la normale aux cernes", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "flowlines.png"), dpi=100)
print("-> diagnostic/flowlines.png")
