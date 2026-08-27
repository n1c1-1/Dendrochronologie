"""Poutre 3 : rubans du rayon poncé EN COULEUR + marqueurs au bord d'attaque.

- rubans RVB pour la reference (fusion) et les 3 eclairages d'origine
- pre-detection placee au BORD D'ATTAQUE de la zone poreuse (convention dendro),
  et non plus au minimum d'intensite
"""
import os, json
import numpy as np
import rawpy
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, map_coordinates,
                           uniform_filter1d)
from scipy.signal import find_peaks
from skimage.registration import phase_cross_correlation

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJ, "sample03")
WORK = os.path.join(PROJ, "travail4")
DIAG = os.path.join(PROJ, "diagnostic")
NAMES = ["DSC03739", "DSC03740", "DSC03741"]

J = json.load(open(os.path.join(WORK, "regle.json")))
P0 = np.array(J["P0"]); u = np.array(J["u"]); n = np.array(J["n"])
t16 = float(J["t16"])
PXCM = 495.8; PXMM = PXCM/10.0

# ---------- recalage : depuis les RAW BRUTS, pas depuis la pile deja recalee ----------
def gray_raw(path):
    with rawpy.imread(path) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    g = rgb[..., 0].astype(np.float32)/65535.
    lo, hi = np.percentile(g, [0.5, 99.5])
    return np.clip((g-lo)/(hi-lo), 0, 1)

box = (slice(1500, 4200), slice(2500, 7500))
REF = gray_raw(os.path.join(SRC, "DSC03738.ARW"))
SH = []
for nm in NAMES:
    g = gray_raw(os.path.join(SRC, nm+".ARW"))
    sh, _, _ = phase_cross_correlation(REF[box], g[box], upsample_factor=10)
    SH.append(np.array(sh))
    print(f"  {nm} : decalage {sh[0]:+.2f}, {sh[1]:+.2f} px")
    del g
del REF

# ---------- coordonnees du ruban ----------
# Bande LARGE de part et d'autre de la ligne de mesure, pour pouvoir suivre
# chaque cerne au-dessus et au-dessous et lever les ambiguites.
# Pas vertical de 2 px : la finesse verticale n'est pas utile pour juger la
# continuite, et cela divise par deux le poids du fichier.
DEMI = 500.0                                   # +/- 500 px = +/- 10 mm
OFF = np.arange(-DEMI, DEMI+1, 2.0)
LIGNE0 = int(np.argmin(np.abs(OFF)))           # rangee de la ligne de reference
TT = np.arange(t16 - 0.6*PXCM, t16 + 6100, 1.0)
CM = (TT - t16)/PXCM
X = P0[0] + TT[:, None]*u[0] + OFF[None, :]*n[0]
Y = P0[1] + TT[:, None]*u[1] + OFF[None, :]*n[1]

def strip_rgb(path, shift):
    """ruban RVB ; 'shift' recale la vue sur DSC03738"""
    with rawpy.imread(path) as raw:
        rgb = raw.postprocess(output_bps=8, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    H, W, _ = rgb.shape
    Ys, Xs = Y - shift[0], X - shift[1]
    out = np.stack([map_coordinates(rgb[..., c].astype(np.float32),
                                    [np.clip(Ys, 0, H-1), np.clip(Xs, 0, W-1)],
                                    order=1) for c in range(3)], -1)
    del rgb
    return out.transpose(1, 0, 2)/255.0            # (hauteur, longueur, 3)

RGBS = []
for k, nm in enumerate(NAMES):
    RGBS.append(strip_rgb(os.path.join(SRC, nm+".ARW"), SH[k]))
    print(f"  ruban {nm} : {RGBS[-1].shape}")
RGBS = np.array(RGBS, np.float32)

# ---------- fusion couleur : on prend la vue la mieux contrastee localement ----------
GR = RGBS.mean(axis=3)
HP = np.array([g - gaussian_filter(g, 12.0) for g in GR])
E = np.array([gaussian_filter(h*h, 40) for h in HP])
sel = np.argmax(E, axis=0)
FUS = np.take_along_axis(RGBS, sel[None, ..., None], 0)[0]
print(f"  fusion : part des vues "
      f"{[f'{100*(sel==k).mean():.0f}%' for k in range(3)]}")

def rehausse_rgb(im, sig=55.0, k=2.4):
    """amplifie le detail local sans toucher la teinte"""
    base = gaussian_filter(im, (sig, sig, 0))
    out = base + (im - base)*k
    lo, hi = np.percentile(out, [1.0, 99.0])
    return np.clip((out-lo)/(hi-lo), 0, 1)

IMGS = [rehausse_rgb(FUS)] + [rehausse_rgb(x) for x in RGBS]
def hfe(x):
    g = x.mean(axis=2)
    return float((g - gaussian_filter(g, 12.0)).std())
print(f"  contraste : reference {hfe(IMGS[0]):.4f} | "
      f"vues {[round(hfe(x), 4) for x in IMGS[1:]]}")

# ---------- profil et pre-detection au BORD D'ATTAQUE ----------
# le profil de mesure ne prend que le voisinage IMMEDIAT de la ligne de reference
DEMI_MES = int(135/2)                          # +/- 135 px, pas vertical de 2
sl = slice(max(0, LIGNE0-DEMI_MES), LIGNE0+DEMI_MES+1)
g = IMGS[0][sl].mean(axis=2).mean(axis=0)
d = g - gaussian_filter1d(g, int(6*PXMM))
rms = np.sqrt(uniform_filter1d(d*d, int(25*PXMM))+1e-12)
z = gaussian_filter1d(d/np.maximum(rms, rms.mean()*0.3), 0.15*PXMM)
mins, _ = find_peaks(-z, prominence=0.35, distance=int(0.55*PXMM))
grad = np.gradient(gaussian_filter1d(z, 3.0))
lead = []
for m in mins:
    a0 = max(0, m - int(0.9*PXMM))
    lead.append(a0 + int(np.argmin(grad[a0:m+1])) if m > a0 else int(m))
lead = np.unique(np.array(lead, int))
print(f"\npre-detection : {len(lead)} cernes au bord d'attaque "
      f"(decalage moyen {np.mean([(mins[i]-lead[min(i,len(lead)-1)]) for i in range(len(mins))])/PXMM:.2f} mm "
      f"vers la moelle par rapport aux minima)")
print(f"  ecart median {np.median(np.diff(CM[lead]))*10:.2f} mm")

np.savez_compressed(os.path.join(WORK, "rayon_couleur.npz"),
                    img=(IMGS[0]*255).astype(np.uint8),
                    img1=(IMGS[1]*255).astype(np.uint8),
                    img2=(IMGS[2]*255).astype(np.uint8),
                    img3=(IMGS[3]*255).astype(np.uint8),
                    cm=CM.astype(np.float32), profil=z.astype(np.float32),
                    pre=lead.astype(np.int32), pre_min=mins.astype(np.int32),
                    px_par_cm=PXCM, ligne0=LIGNE0, pas_vertical=2.0)
print("-> travail4/rayon_couleur.npz")

fig, ax = plt.subplots(2, 1, figsize=(19, 6), sharex=True,
                       gridspec_kw={"height_ratios": [2, 1]})
ax[0].imshow(IMGS[0], aspect="auto", extent=[CM[0], CM[-1], 0, IMGS[0].shape[0]])
for k in lead: ax[0].axvline(CM[k], color="#00e5ff", lw=.8)
ax[0].set_yticks([])
ax[0].set_title(f"Rayon poncé en couleur — {len(lead)} cernes au bord d'attaque",
                fontweight="bold")
ax[1].plot(CM, z, lw=.7); ax[1].plot(CM[lead], z[lead], "v", color="#00a0b0", ms=3)
ax[1].set_xlabel("cm depuis la moelle"); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "rayon_couleur.png"), dpi=110)
print("-> diagnostic/rayon_couleur.png")
