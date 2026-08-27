"""Prepare les images plein format pour le GUI (poutre 3).

Sortie :
  travail4/images.npy      pile (3, H, W, 3) uint8 des 3 eclairages, recales
  travail4/apercu.npy      vue d'ensemble reduite (fusion des 3), pour le choix
                           du centre et du rayon
  travail4/calib.json      echelle px/cm et facteur de reduction de l'apercu
"""
import os, json
import numpy as np
import rawpy
from PIL import Image
from scipy.ndimage import gaussian_filter, shift as ndshift
from skimage.registration import phase_cross_correlation

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJ, "sample03")
WORK = os.path.join(PROJ, "travail4"); os.makedirs(WORK, exist_ok=True)
NAMES = ["DSC03739", "DSC03740", "DSC03741"]
PXCM = 495.8            # calibration lue sur la regle (graduations 15 -> 21)
RED = 8                 # facteur de reduction de l'apercu

def dev(p):
    with rawpy.imread(p) as raw:
        return raw.postprocess(output_bps=8, use_camera_wb=True,
                               no_auto_bright=True, gamma=(2.222, 4.5))

def gris(rgb):
    g = rgb[..., 0].astype(np.float32)/255.
    lo, hi = np.percentile(g, [0.5, 99.5])
    return np.clip((g-lo)/(hi-lo), 0, 1)

print("developpement et recalage...")
ref_rgb = dev(os.path.join(SRC, NAMES[0]+".ARW"))
H, W, _ = ref_rgb.shape
ref_g = gris(ref_rgb)
box = (slice(1500, 4200), slice(2500, 7500))

out = np.lib.format.open_memmap(os.path.join(WORK, "images.npy"), mode="w+",
                                dtype=np.uint8, shape=(3, H, W, 3))
out[0] = ref_rgb
del ref_rgb
for k, nm in enumerate(NAMES[1:], 1):
    rgb = dev(os.path.join(SRC, nm+".ARW"))
    sh, _, _ = phase_cross_correlation(ref_g[box], gris(rgb)[box], upsample_factor=10)
    print(f"  {nm} : decalage {sh[0]:+.2f}, {sh[1]:+.2f} px")
    if np.abs(sh).max() > 0.1:
        for c in range(3):
            out[k, ..., c] = np.clip(
                ndshift(rgb[..., c].astype(np.float32), sh, order=1,
                        mode="nearest"), 0, 255).astype(np.uint8)
    else:
        out[k] = rgb
    del rgb
out.flush()
print(f"images.npy : (3, {H}, {W}, 3) uint8  "
      f"({os.path.getsize(os.path.join(WORK,'images.npy'))/1e6:.0f} Mo)")

# ---- apercu : fusion des 3, reduite ----
S = np.load(os.path.join(WORK, "images.npy"), mmap_mode="r")
small = np.stack([np.asarray(S[k, ::RED, ::RED], np.float32)/255. for k in range(3)])
g = small.mean(axis=3)
hp = np.array([x - gaussian_filter(x, 12.0/RED*4) for x in g])
E = np.array([gaussian_filter(h*h, 40.0/RED*4) for h in hp])
sel = np.argmax(E, axis=0)
ap = np.take_along_axis(small, sel[None, ..., None], 0)[0]
lo, hi = np.percentile(ap, [1, 99])
ap = np.clip((ap-lo)/(hi-lo), 0, 1)
np.save(os.path.join(WORK, "apercu.npy"), (ap*255).astype(np.uint8))
Image.fromarray((ap*255).astype(np.uint8)).save(
    os.path.join(PROJ, "diagnostic", "apercu_poutre3.png"))
print(f"apercu : {ap.shape[1]} x {ap.shape[0]} px (reduction {RED}x)")

json.dump({"px_par_cm": PXCM, "reduction": RED, "H": int(H), "W": int(W)},
          open(os.path.join(WORK, "calib.json"), "w"), indent=1)
print(f"echelle : {PXCM} px/cm  ({PXCM/10:.2f} px/mm)")
print("-> travail4/images.npy, apercu.npy, calib.json")
