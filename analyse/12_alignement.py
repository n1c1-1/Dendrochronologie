"""Etape 3 : redressement des cernes.

Sous perspective + section ovale, un cerne d'indice k apparait au rayon
r_k(theta) ~ rho_k * s(theta), avec s lisse. En coordonnee u = log(r),
cela devient une simple TRANSLATION : u_k(theta) = log(rho_k) + log(s(theta)).
On estime log(s) par correlation croisee de proche en proche, puis on
redresse. Les cernes deviennent alors reellement horizontaux.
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

# ---------- log-polaire ----------
R0, R1 = 90.0, 3150.0
NU  = 2600
NTH = 2160                                  # 1/6 deg
U   = np.linspace(np.log(R0), np.log(R1), NU)
TH  = np.radians(np.linspace(-180, 180, NTH, endpoint=False))
RR  = np.exp(U)

uu, tt = np.meshgrid(U, TH, indexing="ij")
rr = np.exp(uu)
L = map_coordinates(G, [CY + rr*np.sin(tt), CX + rr*np.cos(tt)],
                    order=1, mode="constant", cval=np.nan)
print("log-polaire :", L.shape)

# masque bois : exclut fond, ombre profonde et exterieur
M = np.isfinite(L) & (L > 0.14)
# en log-r, l'espacement des cernes est ~constant : du = dr/r
# 43 px a r=1500 -> du ~ 0.029 ; sur NU=2600 pour ln(3150/90)=3.55 -> 0.00137/pas
# soit ~21 pas par cerne. Detrendage a ~3 cernes = 63 pas.
SIGU = 60
Ld = np.full_like(L, np.nan)
for j in range(NTH):
    c = L[:, j]; m = M[:, j]
    if m.sum() < 300: continue
    f = np.interp(np.arange(NU), np.flatnonzero(m), c[m])
    d = f - gaussian_filter1d(f, SIGU)
    d[~m] = np.nan
    Ld[:, j] = d

# ---------- estimation du decalage log s(theta) ----------
SECT = (-118, -8)                       # secteur de travail (net + eclaire)
deg  = np.degrees(TH)
insect = np.flatnonzero((deg >= SECT[0]) & (deg <= SECT[1]))
seed = insect[len(insect)//2]
print(f"secteur {SECT}, {len(insect)} colonnes, seed a {deg[seed]:.1f} deg")

MAXSH = 90                              # decalage max entre colonnes voisines (pas)
def best_shift(a, b, maxsh=MAXSH):
    """decalage de b par rapport a a, par correlation croisee."""
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 400: return 0.0, 0.0
    a = np.nan_to_num(a - np.nanmean(a[m])); b = np.nan_to_num(b - np.nanmean(b[m]))
    best, bs = -2.0, 0
    for s in range(-maxsh, maxsh+1):
        bb = np.roll(b, s)
        mm = m & np.roll(m, s)
        if mm.sum() < 400: continue
        x, y = a[mm], bb[mm]
        sx, sy = x.std(), y.std()
        if sx < 1e-6 or sy < 1e-6: continue
        r = float(np.dot(x-x.mean(), y-y.mean())/(len(x)*sx*sy))
        if r > best: best, bs = r, s
    return float(bs), best

shift = np.zeros(NTH); corr = np.zeros(NTH)
ref = Ld[:, seed].copy(); acc = 0.0
for direction in (1, -1):
    ref = Ld[:, seed].copy(); acc = 0.0; nref = 1
    j = seed
    while True:
        j += direction
        if j < insect[0] or j > insect[-1]: break
        s, c = best_shift(ref, Ld[:, j], 25)
        acc += s
        shift[j] = acc; corr[j] = c
        # reference glissante : moyenne des colonnes deja recalees
        al = np.roll(np.nan_to_num(Ld[:, j]), int(round(-s)))
        ref = 0.75*np.nan_to_num(ref) + 0.25*al
shift[seed] = 0.0; corr[seed] = 1.0
sm = gaussian_filter1d(shift, 12)         # lissage : s(theta) est lisse
print(f"decalage estime : min {sm[insect].min():.0f}, max {sm[insect].max():.0f} pas "
      f"(soit un facteur d'echelle de {np.exp((sm[insect].max()-sm[insect].min())*(U[1]-U[0])):.2f})")
print(f"correlation moyenne de proche en proche : {corr[insect].mean():.2f}")

# ---------- redressement ----------
La = np.full_like(Ld, np.nan)
for j in insect:
    La[:, j] = map_coordinates(np.nan_to_num(Ld[:, j], nan=0.0),
                               [np.arange(NU) + sm[j]], order=1,
                               mode="constant", cval=0.0)
    mk = map_coordinates(M[:, j].astype(float), [np.arange(NU) + sm[j]],
                         order=1, mode="constant", cval=0.0)
    La[mk < 0.5, j] = np.nan

np.save(os.path.join(WORK, "logpolar_aligned.npy"), La.astype(np.float32))
np.save(os.path.join(WORK, "logpolar_shift.npy"), sm)
json.dump({"U0": float(U[0]), "dU": float(U[1]-U[0]), "NU": NU, "NTH": NTH,
           "sect": SECT, "seed": int(seed)},
          open(os.path.join(WORK, "logpolar.json"), "w"), indent=1)

# ---------- controle visuel ----------
fig, ax = plt.subplots(3, 1, figsize=(18, 13))
sl = slice(insect[0], insect[-1]+1)
ex = [deg[insect[0]], deg[insect[-1]], np.exp(U[-1]), np.exp(U[0])]
def show(a, img, ttl):
    v = np.nanpercentile(img, [2, 98])
    a.imshow(img, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[deg[insect[0]], deg[insect[-1]], NU, 0])
    a.set_title(ttl, fontweight="bold"); a.set_ylabel("index log-rayon")
show(ax[0], Ld[:, sl], "AVANT redressement — les cernes sont inclines")
show(ax[1], La[:, sl], "APRES redressement — les cernes doivent etre HORIZONTAUX")
ax[2].plot(deg[sl], sm[sl], lw=1.5); ax[2].set_ylabel("decalage (pas de log-r)")
ax[2].set_xlabel("angle (deg)"); ax[2].grid(alpha=.3)
ax[2].set_title(f"Fonction de redressement estimee  (correlation moyenne {corr[insect].mean():.2f})")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "alignement.png"), dpi=100)
print("-> diagnostic/alignement.png")
