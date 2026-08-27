"""Etape 3bis : redressement propre.

Modele : un cerne d'indice k est au rayon r_k(theta) = rho_k * s(theta),
s lisse et positif. On estime s(theta) directement par maximisation de
correlation (pas d'ambiguite de signe), puis on construit l'image
"polaire corrigee" Q(rho, theta) dans laquelle les cernes sont horizontaux.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

SECT = (-130.0, -8.0)
NTH  = 976                                   # 0.125 deg dans le secteur
DEG  = np.linspace(SECT[0], SECT[1], NTH)
TH   = np.radians(DEG)
RHO  = np.arange(80.0, 2900.0, 1.0)          # rayon corrige, pas de 1 px
NR   = len(RHO)

def profile(j, s):
    """profil radial brut a l'angle j, pour un facteur d'echelle s."""
    r = RHO * s
    x = CX + r*np.cos(TH[j]); y = CY + r*np.sin(TH[j])
    v = map_coordinates(G, [y, x], order=1, mode="constant", cval=np.nan)
    v[(x < 0) | (x >= G.shape[1]) | (y < 0) | (y >= G.shape[0])] = np.nan
    return v

def hp(v, sig=95):
    """passe-haut : isole l'echelle des cernes"""
    m = np.isfinite(v) & (v > 0.14)
    if m.sum() < 400: return None
    f = np.interp(np.arange(len(v)), np.flatnonzero(m), v[m])
    d = f - gaussian_filter1d(f, sig)
    d[~m] = np.nan
    return d

def corr(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 500: return -2.0
    x, y = a[m], b[m]
    if x.std() < 1e-7 or y.std() < 1e-7: return -2.0
    return float(np.corrcoef(x, y)[0, 1])

SCALES = np.exp(np.linspace(np.log(0.55), np.log(1.75), 121))
seed = int(np.argmin(np.abs(DEG - (-62.0))))
print(f"seed a {DEG[seed]:.1f} deg")

s_est = np.ones(NTH); c_est = np.zeros(NTH)
for direction in (1, -1):
    ref = hp(profile(seed, 1.0)); s_prev = 1.0
    j = seed
    while True:
        j += direction
        if j < 0 or j >= NTH: break
        # on cherche s autour de la valeur precedente (continuite)
        cand = SCALES[(SCALES > s_prev*0.90) & (SCALES < s_prev*1.11)]
        bs, bc, bp = s_prev, -2.0, None
        for s in cand:
            p = hp(profile(j, s))
            if p is None: continue
            c = corr(ref, p)
            if c > bc: bs, bc, bp = s, c, p
        s_est[j], c_est[j] = bs, bc
        s_prev = bs
        if bp is not None:
            ref = np.where(np.isfinite(bp),
                           0.7*np.nan_to_num(ref) + 0.3*np.nan_to_num(bp), ref)
s_est[seed], c_est[seed] = 1.0, 1.0
s_sm = np.exp(gaussian_filter1d(np.log(s_est), 10))
print(f"echelle s(theta) : {s_sm.min():.2f} a {s_sm.max():.2f}"
      f"   correlation moyenne {c_est.mean():.2f}")

# ---------- image polaire corrigee ----------
Q  = np.stack([profile(j, s_sm[j]) for j in range(NTH)], axis=1)
Qd = np.stack([(hp(Q[:, j]) if hp(Q[:, j]) is not None else np.full(NR, np.nan))
               for j in range(NTH)], axis=1)

# ---------- verification objective : contraste du profil moyen ----------
def mean_contrast(D, lo=0, hi=NR):
    p = np.nanmean(D[lo:hi], axis=1)
    p = p[np.isfinite(p)]
    return float(p.std())

Q0  = np.stack([profile(j, 1.0) for j in range(NTH)], axis=1)
Qd0 = np.stack([(hp(Q0[:, j]) if hp(Q0[:, j]) is not None else np.full(NR, np.nan))
                for j in range(NTH)], axis=1)
c_avant = mean_contrast(Qd0, 200, 2200); c_apres = mean_contrast(Qd, 200, 2200)
print(f"contraste du profil moyen : AVANT {c_avant:.5f}  APRES {c_apres:.5f}"
      f"   -> {100*(c_apres/c_avant-1):+.0f} %")

np.save(os.path.join(WORK, "Q.npy"),  Q.astype(np.float32))
np.save(os.path.join(WORK, "Qd.npy"), Qd.astype(np.float32))
np.save(os.path.join(WORK, "scale.npy"), s_sm)
json.dump({"sect": SECT, "nth": NTH, "rho0": float(RHO[0]),
           "drho": 1.0, "nr": NR, "cx": CX, "cy": CY},
          open(os.path.join(WORK, "polar_corr.json"), "w"), indent=1)

fig, ax = plt.subplots(3, 1, figsize=(18, 13))
for a, img, t in ((ax[0], Qd0, "AVANT (cercles parfaits)"),
                  (ax[1], Qd,  "APRES redressement s(theta)")):
    v = np.nanpercentile(img[200:2400], [2, 98])
    a.imshow(img, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
    a.set_title(t + " — les cernes doivent etre horizontaux", fontweight="bold")
    a.set_ylabel("rayon corrige (px)")
ax[2].plot(DEG, s_sm, lw=2, label="facteur d'echelle s(theta)")
ax[2].plot(DEG, c_est, lw=1, alpha=.6, label="correlation locale")
ax[2].legend(); ax[2].grid(alpha=.3); ax[2].set_xlabel("angle (deg)")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "redressement.png"), dpi=100)
print("-> diagnostic/redressement.png")
