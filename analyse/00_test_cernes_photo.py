import os
import numpy as np, os
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

OUT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sample", "DSC03721.JPG")
a = np.asarray(Image.open(SRC).convert("L"), float)

PITH = np.array([4584.0, 3942.0])
RAYONS = {
    "R1_haut":        np.array([5150.0,  950.0]),
    "R2_haut_droite": np.array([6175.0, 1235.0]),
    "R3_droite":      np.array([6650.0, 2100.0]),
    "R4_haut_gauche": np.array([3900.0, 1500.0]),
}

fig, axes = plt.subplots(len(RAYONS) * 2, 1, figsize=(17, 4 * len(RAYONS)))
for k, (nom, P1) in enumerate(RAYONS.items()):
    d = P1 - PITH; L = np.hypot(*d); u = d / L; n = np.array([-u[1], u[0]])
    t = np.linspace(0, L, int(L)); off = np.arange(-50, 51)
    pts = PITH[None,None,:] + t[:,None,None]*u[None,None,:] + off[None,:,None]*n[None,None,:]
    xi = np.clip(pts[...,0].astype(int), 0, a.shape[1]-1)
    yi = np.clip(pts[...,1].astype(int), 0, a.shape[0]-1)
    strip = a[yi, xi]
    raw = strip.mean(axis=1)
    prof = gaussian_filter1d(raw - gaussian_filter1d(raw, 50), 2.5)
    mins, _ = find_peaks(-prof, prominence=2.0, distance=10)
    sp = np.diff(mins) if len(mins) > 1 else np.array([0])
    print(f"{nom:<16} L={int(L):>5}px  minima={len(mins):>3}  "
          f"espacement med={int(np.median(sp)):>3}px  sd_profil={prof.std():.1f}  "
          f"contraste_p2p={prof.max()-prof.min():.0f}")
    axes[2*k].imshow(strip.T, cmap="gray", aspect="auto")
    axes[2*k].set_title(f"{nom} - ruban radial (moelle -> exterieur)")
    axes[2*k].set_yticks([])
    axes[2*k+1].plot(prof, lw=0.9); axes[2*k+1].plot(mins, prof[mins], "rv", ms=4)
    axes[2*k+1].set_xlim(0, len(prof)); axes[2*k+1].set_title(f"{len(mins)} minima candidats")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "test_rayons_03721.png"), dpi=95)
print("ok -> test_rayons_03721.png")
