"""Calibration de l'echelle + choix de la meilleure image de travail."""
import os, glob, json
import numpy as np
import rawpy
from scipy.ndimage import gaussian_filter, label, binary_closing, binary_fill_holes
from PIL import Image

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")

def dev(path):
    with rawpy.imread(path) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    g = rgb[..., 0].astype(np.float32)/65535.
    lo, hi = np.percentile(g, [0.5, 99.5])
    return np.clip((g-lo)/(hi-lo), 0, 1)

FILES = (sorted(glob.glob(os.path.join(PROJ, "sample02", "light", "*.ARW")))
         + sorted(glob.glob(os.path.join(PROJ, "sample02", "scale", "*.ARW"))))
print(f"{'fichier':<16}{'contraste cerne':>17}{'largeur section (px)':>23}")
IM = {}
for f in FILES:
    g = dev(f); IM[os.path.basename(f)] = g
    hp = g - gaussian_filter(g, 14.0)
    # zone de bois : composante connexe texturee autour du centre de l'image
    e = gaussian_filter(hp*hp, 60)
    m = e > np.percentile(e, 55)
    m = binary_fill_holes(binary_closing(m, np.ones((41, 41))))
    lab, n = label(m)
    if lab[3200, 4800]:
        comp = lab[3200, 4800]
    else:
        sizes = np.bincount(lab.ravel()); sizes[0] = 0; comp = sizes.argmax()
    face = lab == comp
    xs = np.nonzero(face.any(axis=0))[0]
    wpx = xs.max()-xs.min()
    box = face & (np.arange(g.shape[0])[:, None] > 1200) & (np.arange(g.shape[0])[:, None] < 5000)
    c = float(hp[box].std()) if box.sum() > 1e6 else float(hp[1500:5000, 2500:7000].std())
    print(f"{os.path.basename(f):<16}{c:>17.4f}{wpx:>23}")
    IM[os.path.basename(f)] = (g, c, wpx)

# ---------- echelle ----------
# la poutre fait 21.0 cm de large (mesure au metre)
LARGEUR_CM = 21.0
best = max(IM.items(), key=lambda kv: kv[1][1])
nm, (g, c, wpx) = best
pxmm = wpx/(LARGEUR_CM*10)
print(f"\nmeilleure image : {nm} (contraste {c:.4f})")
print(f"largeur mesuree : {wpx} px pour {LARGEUR_CM} cm  ->  {pxmm:.2f} px/mm")
print(f"\nconsequences pour la detection :")
for mm in (0.5, 0.8, 1.0, 1.5, 2.0, 3.0):
    print(f"   cerne de {mm:.1f} mm = {mm*pxmm:.0f} px")
print(f"\nplage plausible chene (0.6 a 2.5 mm) : {0.6*pxmm:.0f} a {2.5*pxmm:.0f} px")
json.dump({"px_par_mm": pxmm, "largeur_cm": LARGEUR_CM, "largeur_px": int(wpx),
           "meilleure_image": nm},
          open(os.path.join(WORK, "echelle.json"), "w"), indent=1)
np.save(os.path.join(WORK, "gray_best.npy"), g.astype(np.float32))
print(f"-> travail3/echelle.json + gray_best.npy ({nm})")
