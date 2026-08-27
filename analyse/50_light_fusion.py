"""Poutre 2 (serie 'light') : developpement, recalage et FUSION des 3 eclairages.

Chaque vue revele les cernes perpendiculaires a son faisceau. On combine en
ponderant chaque zone par l'energie haute frequence locale : chaque cerne est
pris dans la vue qui l'eclaire le mieux.
"""
import os, glob
import numpy as np
import rawpy
from PIL import Image
from scipy.ndimage import gaussian_filter, uniform_filter, shift as ndshift
from skimage.registration import phase_cross_correlation

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJ, "sample02", "light")
WORK = os.path.join(PROJ, "travail3"); os.makedirs(WORK, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic")

files = sorted(glob.glob(os.path.join(SRC, "*.ARW")))
print("RAW :", [os.path.basename(f) for f in files])

GS = []
for f in files:
    with rawpy.imread(f) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    rgb = rgb.astype(np.float32)/65535.
    g = rgb[..., 0]                        # canal rouge : meilleur contraste (cf etape 40)
    lo, hi = np.percentile(g, [0.5, 99.5])
    GS.append(np.clip((g-lo)/(hi-lo), 0, 1))
    print(f"  {os.path.basename(f)} : mediane {np.median(GS[-1]):.3f}")

# ---- recalage (trepied : decalage sub-pixel attendu faible) ----
ref = GS[0]
ALIGNED = [ref]
for k, g in enumerate(GS[1:], 1):
    sh, err, _ = phase_cross_correlation(ref[::4, ::4], g[::4, ::4],
                                         upsample_factor=20)
    sh = np.array(sh)*4
    print(f"  vue {k} : decalage {sh[0]:+.1f}, {sh[1]:+.1f} px")
    ALIGNED.append(ndshift(g, sh, order=1, mode="nearest") if np.abs(sh).max() > 0.5 else g)
A = np.array(ALIGNED)
print("pile :", A.shape)

# ---- fusion ponderee par l'energie a l'echelle des cernes ----
HP = np.array([a - gaussian_filter(a, 14.0) for a in A])
E = np.array([uniform_filter(h*h, 90) for h in HP])
Wt = E / np.maximum(E.sum(axis=0, keepdims=True), 1e-12)
FUS = (Wt*HP).sum(axis=0)
BASE = A.mean(axis=0)
G = np.clip(gaussian_filter(BASE, 14.0) + FUS, 0, 1)
np.save(os.path.join(WORK, "gray.npy"), G.astype(np.float32))

def hfe(x):
    return float((x - gaussian_filter(x, 14.0))[1500:5000, 2500:7000].std())
for k, a in enumerate(A):
    print(f"  contraste cerne vue {k} : {hfe(a):.4f}")
print(f"  contraste cerne moyenne simple : {hfe(BASE):.4f}")
print(f"  contraste cerne FUSION ponderee : {hfe(G):.4f}")

from skimage.exposure import equalize_adapthist
sm = G[::4, ::4]
Image.fromarray((equalize_adapthist(sm, kernel_size=(120, 120),
                                    clip_limit=0.015)*255).astype(np.uint8)) \
     .save(os.path.join(DIAG, "light_fusion.png"))
print("-> travail3/gray.npy  |  diagnostic/light_fusion.png")
