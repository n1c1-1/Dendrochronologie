"""Poutre 2 (sample02) : developpement RAW et premiere lecture."""
import os
import numpy as np
import rawpy
from PIL import Image
from skimage.exposure import equalize_adapthist

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail2"); os.makedirs(WORK, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic")
ARW = os.path.join(PROJ, "sample02", "DSC03722.ARW")

npy = os.path.join(WORK, "gray.npy")
if not os.path.exists(npy):
    with rawpy.imread(ARW) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5),
                              highlight_mode=rawpy.HighlightMode.Clip)
    rgb = rgb.astype(np.float32)/65535.
    print("RAW developpe :", rgb.shape)
    # contraste des cernes par canal, sur une zone de bois
    box = rgb[2000:4500, 3000:6500]
    from scipy.ndimage import gaussian_filter1d
    best, bw, bn = -1, None, None
    for nm, w in {"rouge": (1,0,0), "vert": (0,1,0), "bleu": (0,0,1),
                  "luma": (.299,.587,.114), "vert+bleu": (0,.5,.5)}.items():
        m = box @ np.array(w, np.float32)
        c = float((m - gaussian_filter1d(m, 30, axis=0)).std())
        print(f"   canal {nm:<10} contraste {c:.4f}")
        if c > best: best, bw, bn = c, w, nm
    print(f"-> canal retenu : {bn}")
    g = rgb @ np.array(bw, np.float32)
    lo, hi = np.percentile(g, [0.5, 99.5])
    g = np.clip((g-lo)/(hi-lo), 0, 1)
    np.save(npy, g.astype(np.float32))
G = np.load(npy)
print("image de travail :", G.shape, "| mediane", round(float(np.median(G)), 3))

# apercu a contraste egalise, pour reperer la moelle
sm = G[::4, ::4]
eq = equalize_adapthist(sm, kernel_size=(120, 120), clip_limit=0.015)
Image.fromarray((eq*255).astype(np.uint8)).save(os.path.join(DIAG, "poutre2_apercu.png"))
print("-> diagnostic/poutre2_apercu.png", eq.shape)
