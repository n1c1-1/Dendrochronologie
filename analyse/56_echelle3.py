"""Echelle : boite englobante de la section, recoupee sur 210 x 180 mm."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import (gaussian_filter, uniform_filter, label,
                           binary_closing, binary_fill_holes, binary_opening)

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
g = np.load(os.path.join(WORK, "gray_best.npy"))
H, W = g.shape

# on ignore la bande de la regle (tres claire, en bas)
lumrow = gaussian_filter(g, 8).mean(axis=1)
ruler_y = int(np.argmax(lumrow[int(0.7*H):]) + 0.7*H)
top = np.zeros_like(g, bool); top[:ruler_y-120] = True
print(f"regle detectee vers y={ruler_y} ; on analyse au-dessus de {ruler_y-120}")

hp = g - gaussian_filter(g, 14.0)
tex = gaussian_filter(np.sqrt(uniform_filter(hp*hp, 70)), 25)
m = (tex > np.percentile(tex[top], 72)) & top
m = binary_opening(m, np.ones((25, 25)))
m = binary_fill_holes(binary_closing(m, np.ones((81, 81))))
lab, n = label(m)
sizes = np.bincount(lab.ravel()); sizes[0] = 0
face = lab == sizes.argmax()
ys, xs = np.nonzero(face)
wpx, hpx = xs.max()-xs.min(), ys.max()-ys.min()
print(f"section : x {xs.min()}-{xs.max()} ({wpx} px)  y {ys.min()}-{ys.max()} ({hpx} px)")
print(f"  surface {100*face.mean():.0f} % de l'image")

s_w, s_h = wpx/210.0, hpx/180.0
print(f"\n  echelle par la largeur (210 mm) : {s_w:.2f} px/mm")
print(f"  echelle par la hauteur  (180 mm) : {s_h:.2f} px/mm")
print(f"  ecart entre les deux : {100*abs(s_w-s_h)/((s_w+s_h)/2):.0f} %")
PXMM = 0.5*(s_w+s_h)
print(f"\n=== ECHELLE : {PXMM:.2f} px/mm ===")
print(f"\nlargeur de cerne :")
for mm in (0.6, 0.8, 1.0, 1.3, 1.8, 2.5):
    print(f"   {mm:.1f} mm -> {mm*PXMM:>5.0f} px")

# rayon max depuis la moelle -> nombre de cernes attendu
J = json.load(open(os.path.join(WORK, "pith.json")))
print(f"\n(moelle de la serie 'light' : ({J['cx']:.0f},{J['cy']:.0f}) — "
      f"a re-estimer sur cette image)")
json.dump({"px_par_mm": PXMM, "w_px": int(wpx), "h_px": int(hpx),
           "x0": int(xs.min()), "x1": int(xs.max()),
           "y0": int(ys.min()), "y1": int(ys.max())},
          open(os.path.join(WORK, "echelle.json"), "w"), indent=1)
np.save(os.path.join(WORK, "face_mask.npy"), face)

fig, ax = plt.subplots(figsize=(14, 9))
ax.imshow(g[::6, ::6], cmap="gray")
ov = face[::6, ::6]
ax.contour(ov, levels=[.5], colors="#00e5ff", linewidths=1.5)
ax.plot([xs.min()/6, xs.max()/6], [ys.max()/6, ys.max()/6], "r-", lw=2)
ax.plot([xs.min()/6, xs.min()/6], [ys.min()/6, ys.max()/6], "y-", lw=2)
ax.set_title(f"Section detectee : {wpx} x {hpx} px pour 210 x 180 mm "
             f"-> {PXMM:.2f} px/mm", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "echelle_section.png"), dpi=100)
print("-> diagnostic/echelle_section.png")
