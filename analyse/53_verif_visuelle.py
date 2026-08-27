"""Verification visuelle 1:1 : quel est le VRAI espacement des cernes ?"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json"))); CX, CY = J["cx"], J["cy"]

# ruban radial large et bien eclaire, a 1:1
ANG = -140.0
HW = 90
r = np.arange(200.0, 3400.0, 1.0)
t = np.radians(ANG); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
off = np.arange(-HW, HW+1, 1.0)
X = CX + r[:, None]*u[0] + off[None, :]*n[0]
Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
V = map_coordinates(G, [Y, X], order=1, mode="nearest").T      # (2HW+1, nr)

hp = V - gaussian_filter1d(V, 30.0, axis=1)
prof = hp.mean(axis=0)
rms = np.sqrt(uniform_filter1d(prof*prof, 220)+1e-12)
z = gaussian_filter1d(prof/np.maximum(rms, rms.mean()*0.3), 2.0)

# spectre local : quelle periode domine reellement ?
from numpy.fft import rfft, rfftfreq
for lo, hi in ((200, 1200), (1200, 2200), (2200, 3200)):
    s = z[(r >= lo) & (r < hi)]
    s = s - s.mean()
    F = np.abs(rfft(s*np.hanning(len(s))))**2
    fr = rfftfreq(len(s), 1.0)
    b = (fr > 1/120) & (fr < 1/12)
    k = np.argmax(F[b])
    print(f"  rayon {lo}-{hi} px : periode dominante {1/fr[b][k]:.1f} px")

fig, axes = plt.subplots(6, 1, figsize=(19, 15))
SEG = 540
for i, ax in enumerate(axes):
    a, b = 200+i*SEG, min(200+(i+1)*SEG, 3400)
    m = (r >= a) & (r < b)
    sub = V[:, m]
    ax.imshow(sub, aspect="auto", cmap="gray", extent=[a, b, -HW, HW],
              vmin=np.percentile(sub, 2), vmax=np.percentile(sub, 98))
    zz = z[m]; rr = r[m]
    for prom, dm, col, y0 in ((0.6, 22, "#ff3b30", HW), (0.9, 34, "#00e5ff", -HW)):
        pk, _ = find_peaks(-zz, prominence=prom, distance=dm)
        for p in pk:
            ax.plot([rr[p], rr[p]], [y0, y0-30*np.sign(y0)], color=col, lw=1.3)
    ax.set_yticks([]); ax.set_ylabel(f"{a}-{b}")
axes[0].set_title(f"Ruban radial 1:1 a {ANG:.0f} deg — rouge (haut) : prom 0.6/d22  |  "
                  f"cyan (bas) : prom 0.9/d34", fontweight="bold")
axes[-1].set_xlabel("rayon (px)")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "verif_1a1.png"), dpi=105)
print("-> diagnostic/verif_1a1.png")
