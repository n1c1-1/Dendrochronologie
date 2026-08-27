"""Mesure avec la largeur de cerne validee a l'oeil (~3.8 mm)."""
import os, json, glob, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray_best.npy")); H, W = G.shape
PXMM = 30.0
CX, CY = 3825.0, 4658.0

# reperes lus a l'oeil par l'utilisateur sur le rayon -140 deg (mm)
REPERES = np.array([11.0, 14.9, 19.3, 23.3, 26.1])
print(f"reperes visuels : {REPERES} mm")
print(f"  espacements : {np.diff(REPERES).round(1)} mm  ->  moyenne "
      f"{np.diff(REPERES).mean():.2f} mm = {np.diff(REPERES).mean()*PXMM:.0f} px")
LARG = float(np.diff(REPERES).mean())

def strip(ang, r0, r1, hw=110):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, 1.0); off = np.arange(-hw, hw+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    ok = (X > 2) & (X < W-3) & (Y > 2) & (Y < H-3)
    V = np.where(ok, map_coordinates(G, [np.clip(Y, 0, H-1), np.clip(X, 0, W-1)],
                                     order=1), np.nan)
    return r, V

def profile(V):
    hp = np.nan_to_num(V) - gaussian_filter(np.nan_to_num(V), (2.5*LARG*PXMM, 3))
    p = np.nanmean(hp, axis=1)
    rms = np.sqrt(uniform_filter1d(p*p, int(6*LARG*PXMM))+1e-12)
    return gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), 0.25*LARG*PXMM*0.3)

def bord(ang):
    r, V = strip(ang, 150, 5200, hw=40)
    hp = np.nan_to_num(V) - gaussian_filter1d(np.nan_to_num(V), 30.0, axis=0)
    loc = gaussian_filter1d(np.sqrt(np.nanmean(hp*hp, axis=1)), 120)
    ref = np.nanmedian(loc[300:1500]); k = len(r)-1
    while k > 700 and not (loc[k-250:k] < 0.4*ref).all(): k -= 1
    return r[k] if k > 700 else np.nan

ANGLES = [-160, -140, -120, -100, -80, -60, -40, -20]
print(f"\n{'angle':>7}{'bord mm':>10}{'cernes':>8}{'larg.moy mm':>13}{'cv':>7}")
SER = {}
for a in ANGLES:
    b = bord(a)
    if not np.isfinite(b) or b < 60*PXMM: print(f"{a:>7}   bord non trouve"); continue
    r, V = strip(a, 6*PXMM, b-0.6*LARG*PXMM)
    z = profile(V)
    pk, _ = find_peaks(z, prominence=0.5, distance=int(0.55*LARG*PXMM))
    rr = r[pk]
    if len(rr) < 8: print(f"{a:>7}{b/PXMM:>10.0f}   trop peu"); continue
    w = np.diff(rr)/PXMM
    SER[a] = rr/PXMM
    print(f"{a:>7}{b/PXMM:>10.0f}{len(rr):>8}{w.mean():>13.2f}{w.std()/w.mean():>7.2f}")

if SER:
    ns = [len(v) for v in SER.values()]
    print(f"\nnombre de cernes : {ns}  ->  mediane {int(np.median(ns))}")
    rmax = max(v.max() for v in SER.values())
    print(f"rayon maximal mesure : {rmax:.0f} mm")
    print(f"estimation de l'age : {rmax/LARG:.0f} cernes si {LARG:.1f} mm/cerne")

json.dump({"pxmm": PXMM, "largeur_mm": LARG,
           "series": {str(k): v.tolist() for k, v in SER.items()}},
          open(os.path.join(WORK, "serie_4mm.json"), "w"), indent=1)

fig, ax = plt.subplots(figsize=(15, 6))
for a, v in SER.items():
    ax.plot(v[1:], np.diff(v), "o-", ms=3, lw=1, label=f"{a} deg ({len(v)})")
ax.set_xlabel("rayon depuis la moelle (mm)"); ax.set_ylabel("largeur de cerne (mm)")
ax.legend(ncol=4, fontsize=8); ax.grid(alpha=.3)
ax.set_title(f"Poutre 2 — largeurs de cernes (echelle {PXMM:.0f} px/mm, "
             f"cerne moyen {LARG:.1f} mm)", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "serie_4mm.png"), dpi=110)
print("-> diagnostic/serie_4mm.png")
