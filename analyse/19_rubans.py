"""Etape 8 : rendu des rubans radiaux avec leur profil, pour lecture directe."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

ANGLES = [-80.0, -65.0, -50.0, -38.0, -26.0]
HW, RSTEP, RMAX = 45, 0.5, 3400.0

def strip(a):
    t = np.radians(a); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(60.0, RMAX, RSTEP); off = np.arange(-HW, HW+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
    V[(X < 1) | (X >= G.shape[1]-1) | (Y < 1) | (Y >= G.shape[0]-1)] = np.nan
    return r, V

fig, axes = plt.subplots(len(ANGLES)*2, 1, figsize=(19, 2.7*len(ANGLES)),
                         gridspec_kw={"height_ratios": [1.1, 1]*len(ANGLES)})
for i, a in enumerate(ANGLES):
    r, V = strip(a)
    img = np.nanmean(V.reshape(len(r), -1), axis=1)
    ax1, ax2 = axes[2*i], axes[2*i+1]
    v = np.nanpercentile(V, [1, 99])
    ax1.imshow(V.T, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
               extent=[r[0], r[-1], -HW, HW])
    ax1.set_ylabel(f"{a:.0f} deg", fontweight="bold"); ax1.set_yticks([])
    ax2.plot(r, gaussian_filter1d(np.nan_to_num(img, nan=np.nanmean(img)), 6), lw=1)
    ax2.set_xlim(r[0], r[-1]); ax1.set_xlim(r[0], r[-1]); ax2.grid(alpha=.3)
    ax2.set_ylabel("luminance")
    for x in range(0, int(RMAX), 250):
        ax1.axvline(x, color="#ff3", lw=.5, alpha=.5)
        ax2.axvline(x, color="#ff3", lw=.5, alpha=.5)
axes[-1].set_xlabel("rayon depuis la moelle (px) — graduations tous les 250 px")
axes[0].set_title("Rubans radiaux bruts + luminance moyenne : ou s'arrete le bois ?",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "rubans.png"), dpi=95)
print("-> diagnostic/rubans.png")
