"""Etape 1 : developpement RAW, recentrage sur la moelle, deroule polaire.

Sortie : polar.npy (image polaire), pith.json (position moelle affinee),
         diagnostic/polaire.png (controle visuel)
"""
import os, json
import numpy as np
import rawpy
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); os.makedirs(WORK, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic")
# NB : DSC03721.ARW n'existe pas (la serie de RAW s'arrete a 03720).
# On travaille donc sur le JPG, qui est de toute facon la photo la plus nette.
SRC  = os.path.join(PROJ, "sample", "DSC03721.JPG")

# ---------- 1. choix du canal donnant le meilleur contraste de cernes ----------
npy = os.path.join(WORK, "gray.npy")
if not os.path.exists(npy):
    rgb = np.asarray(Image.open(SRC), dtype=np.float32) / 255.0
    # zone de test : secteur net et eclaire, autour du rayon R2 des essais
    box = rgb[900:2600, 4600:6200]
    CANDS = {
        "rouge":   (1, 0, 0), "vert": (0, 1, 0), "bleu": (0, 0, 1),
        "luma":    (0.299, 0.587, 0.114),
        "bleu+vert": (0.0, 0.45, 0.55),
        "bleu-rouge": (-0.5, 0.3, 1.2),
    }
    def contrast_of(w):
        m = box @ np.array(w, np.float32)
        m = m - gaussian_filter1d(m, 30, axis=0)
        return float(m.std())
    scores = {k: contrast_of(w) for k, w in CANDS.items()}
    bestc = max(scores, key=scores.get)
    print("contraste des cernes par canal :",
          ", ".join(f"{k} {v:.4f}" for k, v in sorted(scores.items(), key=lambda x: -x[1])))
    print(f"-> canal retenu : {bestc}")
    g = rgb @ np.array(CANDS[bestc], np.float32)
    g = (g - np.nanpercentile(g, 0.5)) / (np.nanpercentile(g, 99.5) - np.nanpercentile(g, 0.5))
    np.save(npy, np.clip(g, 0, 1).astype(np.float32))
G = np.load(npy)
H, W = G.shape
print("image de travail :", G.shape)

# ---------- 2. deroule polaire ----------
RMIN, RMAX = 60, 3150
NR = RMAX - RMIN
NTH = 1440                                    # 0.25 deg
TH = np.linspace(-np.pi, np.pi, NTH, endpoint=False)

def polar(cx, cy, rmax=RMAX, nth=NTH, order=1):
    r = np.arange(RMIN, rmax)
    rr, tt = np.meshgrid(r, TH[:nth] if nth == NTH else
                         np.linspace(-np.pi, np.pi, nth, endpoint=False), indexing="ij")
    x = cx + rr * np.cos(tt); y = cy + rr * np.sin(tt)
    return map_coordinates(G, [y, x], order=order, mode="constant", cval=np.nan)

def detrend_cols(P, s=45):
    """retire la tendance lente le long du rayon (eclairage, vignettage)"""
    out = np.empty_like(P)
    for j in range(P.shape[1]):
        c = P[:, j]
        m = np.isfinite(c)
        if m.sum() < 50: out[:, j] = np.nan; continue
        f = np.interp(np.arange(len(c)), np.flatnonzero(m), c[m])
        out[:, j] = f - gaussian_filter1d(f, s)
        out[~m, j] = np.nan
    return out

# secteur net et bien eclaire (haut / haut-droite), repere par les tests prealables
SECT = (-115, -15)                              # degres
sel = (np.degrees(TH) >= SECT[0]) & (np.degrees(TH) <= SECT[1])

def contrast_score(cx, cy):
    """qualite du centre : plus les cernes sont alignes en r, plus le profil
    moyen sur le secteur est contraste."""
    P = polar(cx, cy, rmax=2400, order=1)[:, sel]
    D = detrend_cols(P)
    prof = np.nanmean(D, axis=1)
    prof = prof[np.isfinite(prof)]
    return float(np.nanstd(prof))

# ---------- 3. affinage de la moelle ----------
cx0, cy0 = 4584.0, 3942.0
best = (contrast_score(cx0, cy0), cx0, cy0)
print(f"score initial ({cx0:.0f},{cy0:.0f}) = {best[0]:.5f}")
for step in (80, 30, 12, 5):
    improved = True
    while improved:
        improved = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == 0 and dy == 0: continue
                s = contrast_score(best[1] + dx, best[2] + dy)
                if s > best[0]:
                    best = (s, best[1] + dx, best[2] + dy); improved = True
    print(f"  pas {step:>3} -> ({best[1]:.0f},{best[2]:.0f}) score {best[0]:.5f}")
score, CX, CY = best
print(f"MOELLE affinee : ({CX:.0f}, {CY:.0f})   gain de contraste "
      f"{100*(score/contrast_score(cx0,cy0)-1):+.0f}%")

# ---------- 4. polaire finale ----------
P = polar(CX, CY)
D = detrend_cols(P)
np.save(os.path.join(WORK, "polar_raw.npy"), P.astype(np.float32))
np.save(os.path.join(WORK, "polar_det.npy"), D.astype(np.float32))
json.dump({"cx": CX, "cy": CY, "rmin": RMIN, "rmax": RMAX, "nth": NTH,
           "secteur_deg": SECT}, open(os.path.join(WORK, "pith.json"), "w"), indent=1)

# ---------- 5. controle visuel ----------
fig, ax = plt.subplots(2, 1, figsize=(17, 9))
ext = [-180, 180, RMAX, RMIN]
ax[0].imshow(P.T if False else P, aspect="auto", cmap="gray",
             extent=[-180, 180, RMAX, RMIN])
ax[0].set_title(f"Deroule polaire brut autour de la moelle ({CX:.0f},{CY:.0f}) — "
                f"les cernes doivent apparaitre HORIZONTAUX", fontweight="bold")
ax[0].set_ylabel("rayon (px)"); ax[0].axvline(SECT[0], color="r"); ax[0].axvline(SECT[1], color="r")
v = np.nanpercentile(D, [2, 98])
ax[1].imshow(D, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[-180, 180, RMAX, RMIN])
ax[1].set_title("Apres retrait de la tendance d'eclairage — secteur retenu entre les traits rouges")
ax[1].set_xlabel("angle (deg, -90 = vers le haut)"); ax[1].set_ylabel("rayon (px)")
ax[1].axvline(SECT[0], color="r"); ax[1].axvline(SECT[1], color="r")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "polaire.png"), dpi=100)
print("-> diagnostic/polaire.png")
