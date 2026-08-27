"""Echelle : mesure des bords de la section ET des graduations du kutch."""
import os, json
import numpy as np
import rawpy
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, uniform_filter
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
with rawpy.imread(os.path.join(PROJ, "sample02", "scale", "DSC03731.ARW")) as raw:
    rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                          no_auto_bright=True, gamma=(2.222, 4.5))
g = rgb[..., 0].astype(np.float32)/65535.
lo, hi = np.percentile(g, [0.5, 99.5]); g = np.clip((g-lo)/(hi-lo), 0, 1)
H, W = g.shape
print("image", g.shape)
np.save(os.path.join(WORK, "gray_best.npy"), g.astype(np.float32))

# ---------- 1. bords de la section (bande a mi-hauteur du bois) ----------
band = slice(2600, 3600)                      # bien dans la section, au-dessus de la regle
hp = g - gaussian_filter(g, 14.0)
tex = np.sqrt(uniform_filter(hp*hp, 80))[band].mean(axis=0)
lum = gaussian_filter(g, 25)[band].mean(axis=0)
sig = gaussian_filter1d(tex*lum, 40)
thr = 0.35*np.percentile(sig, 98)
on = sig > thr
xs = np.flatnonzero(on)
# plus longue plage continue
brk = np.flatnonzero(np.diff(xs) > 50)
segs = np.split(xs, brk+1)
seg = max(segs, key=len)
x0, x1 = seg[0], seg[-1]
wpx = x1-x0
print(f"\nsection : bords x = {x0} a {x1}  ->  {wpx} px pour 210 mm")
pxmm_sec = wpx/210.0
print(f"  echelle par la section : {pxmm_sec:.2f} px/mm")

# ---------- 2. graduations du kutch ----------
# la regle est la bande tres claire en bas
row = gaussian_filter(g, 6)
brightrows = np.flatnonzero(row.mean(axis=1) > np.percentile(row.mean(axis=1), 97))
ry = int(np.median(brightrows)) if len(brightrows) else 5200
print(f"\nregle : bande claire vers y = {ry}")
strip = g[ry-60:ry+60].mean(axis=0)
s = strip - gaussian_filter1d(strip, 60)
pk, _ = find_peaks(-s, prominence=0.02, distance=15)
if len(pk) > 30:
    d = np.diff(pk)
    med = float(np.median(d))
    good = d[(d > 0.6*med) & (d < 1.6*med)]
    print(f"  {len(pk)} graduations, espacement median {med:.1f} px "
          f"({len(good)} coherentes, ecart-type {good.std():.1f})")
    # sur un kutch 1:100, la petite graduation = 1 m au 1/100 = 1 mm reel...
    # en fait les petits traits valent 0.1 m -> 1 mm sur la regle
    print(f"  si petit trait = 1 mm : {med:.2f} px/mm (plan de la REGLE)")
    pxmm_reg = med
else:
    pxmm_reg = None
    print("  graduations non detectees de facon fiable")

PXMM = pxmm_sec
print(f"\n=== ECHELLE RETENUE : {PXMM:.2f} px/mm (mesure sur la section) ===")
if pxmm_reg:
    print(f"    (kutch : {pxmm_reg:.2f} px/mm, plan plus proche de l'objectif — "
          f"ecart {100*(pxmm_reg/PXMM-1):+.0f} %)")
print(f"\nlargeur de cerne attendue pour du chene :")
for mm in (0.6, 0.8, 1.0, 1.3, 1.8, 2.5):
    print(f"   {mm:.1f} mm -> {mm*PXMM:>5.0f} px")
json.dump({"px_par_mm": PXMM, "x0": int(x0), "x1": int(x1),
           "px_par_mm_regle": pxmm_reg}, open(os.path.join(WORK, "echelle.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 7))
ax[0].plot(sig); ax[0].axhline(thr, color="r", ls="--")
ax[0].axvline(x0, color="g"); ax[0].axvline(x1, color="g")
ax[0].set_title(f"Detection des bords de la section : {wpx} px = 210 mm "
                f"-> {PXMM:.2f} px/mm", fontweight="bold")
ax[1].plot(strip, lw=.6)
if len(pk) > 30: ax[1].plot(pk, strip[pk], "rv", ms=3)
ax[1].set_title("Graduations du kutch")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "echelle.png"), dpi=100)
print("-> diagnostic/echelle.png")
