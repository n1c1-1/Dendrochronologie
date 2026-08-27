"""Le comptage correspond-il a ce que contient l'image ?

On compare la periode dominante du signal image le long du rayon choisi
avec l'espacement moyen des cernes marques. Un facteur 2 signalerait un
comptage a moitie (ou double).
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
CAL = json.load(open(os.path.join(WORK, "calib.json")))
PXCM = float(CAL["px_par_cm"]); PXMM = PXCM/10.0; RED = int(CAL["reduction"])
PILE = np.load(os.path.join(WORK, "images.npy"), mmap_mode="r")
P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
A = np.array(P["A_apercu"])*RED; B = np.array(P["B_apercu"])*RED
pos = np.array(P["positions_cm"], float)
W = np.diff(pos)*10
print(f"marquage : {len(pos)} cernes, espacement moyen {W.mean():.3f} mm, "
      f"median {np.median(W):.3f} mm")

# ---- ruban le long du rayon choisi ----
v = B-A; L = float(np.hypot(*v)); u = v/L; n = np.array([-u[1], u[0]])
t = np.arange(0.0, L, 1.0)
off = np.arange(-140.0, 141.0, 2.0)
X = A[0]+t[:, None]*u[0]+off[None, :]*n[0]
Y = A[1]+t[:, None]*u[1]+off[None, :]*n[1]
H, Wd = PILE.shape[1], PILE.shape[2]
X = np.clip(X, 0, Wd-1); Y = np.clip(Y, 0, H-1)
x0, y0 = int(X.min()), int(Y.min())
sub = np.asarray(PILE[:, y0:int(Y.max())+2, x0:int(X.max())+2], np.float32)/255.
S = np.stack([np.stack([map_coordinates(sub[k, ..., c], [Y-y0, X-x0], order=1)
                        for c in range(3)], -1).transpose(1, 0, 2)
              for k in range(sub.shape[0])])
g = S.mean(axis=3); hp = np.array([a-gaussian_filter(a, 12.) for a in g])
E = np.array([gaussian_filter(h*h, 40) for h in hp])
sel = np.argmax(E, axis=0)
fus = np.take_along_axis(g, sel[None], 0)[0]
cm = t/PXCM
print(f"ruban : {fus.shape}, rayon 0-{cm[-1]:.2f} cm")

prof = fus.mean(axis=0)
d = prof - gaussian_filter1d(prof, int(8*PXMM))
rms = np.sqrt(uniform_filter1d(d*d, int(30*PXMM))+1e-12)
z = d/np.maximum(rms, rms.mean()*0.3)

# ---- periode dominante, par tranche ----
from numpy.fft import rfft, rfftfreq
print(f"\n=== periode dominante du SIGNAL IMAGE, par tranche ===")
print(f"{'tranche (cm)':>16}{'periode (mm)':>15}{'puissance':>12}")
FIN = float(P["fin_bois_cm"])
bornes = np.linspace(0.3, min(FIN, cm[-1]), 6)
per = []
for a, b in zip(bornes[:-1], bornes[1:]):
    m = (cm >= a) & (cm < b)
    s = z[m] - z[m].mean()
    if len(s) < 400: continue
    F = np.abs(rfft(s*np.hanning(len(s))))**2
    fr = rfftfreq(len(s), 1.0)          # cycles / pixel
    band = (fr > 1/(6*PXMM)) & (fr < 1/(0.35*PXMM))
    k = int(np.argmax(F[band]))
    p_mm = 1.0/fr[band][k]/PXMM
    rel = F[band][max(0,k-2):k+3].sum()/F[band].sum()
    per.append(p_mm)
    print(f"{a:>7.2f}-{b:<8.2f}{p_mm:>15.3f}{100*rel:>11.0f} %")
per = np.array(per)
print(f"\n  periode dominante moyenne : {per.mean():.3f} mm")
print(f"  espacement des cernes marques : {W.mean():.3f} mm")
rap = W.mean()/per.mean()
print(f"  RAPPORT = {rap:.2f}")
if rap > 1.6:
    print("  -> le marquage est environ DEUX FOIS trop espace : "
          "il manque un cerne sur deux !")
elif rap < 0.65:
    print("  -> le marquage est environ deux fois trop serre")
else:
    print("  -> coherent")

# ---- detection fine, sans a priori ----
for prom in (0.25, 0.35, 0.5, 0.7):
    zz = gaussian_filter1d(z, 0.12*PXMM)
    pk, _ = find_peaks(-zz, prominence=prom, distance=int(0.3*PXMM))
    pk = pk[cm[pk] <= FIN]
    if len(pk) > 3:
        ww = np.diff(cm[pk])*10
        print(f"  detection prominence {prom:.2f} : {len(pk)} cernes, "
              f"espacement median {np.median(ww):.3f} mm")

fig, ax = plt.subplots(2, 1, figsize=(17, 8))
m = cm <= min(FIN, 3.0)
ax[0].imshow(fus[:, m], aspect="auto", cmap="gray",
             extent=[0, cm[m][-1], 0, fus.shape[0]])
for p_ in pos[pos <= cm[m][-1]]:
    ax[0].axvline(p_, color="#ff3b30", lw=1.2)
ax[0].set_yticks([]); ax[0].set_title(
    f"3 premiers cm — traits rouges = VOS marques "
    f"(espacement {W.mean():.2f} mm ; periode image {per.mean():.2f} mm)",
    fontweight="bold")
ax[1].plot(cm[m], z[m], lw=.8)
for p_ in pos[pos <= cm[m][-1]]:
    ax[1].axvline(p_, color="#ff3b30", lw=1.0, alpha=.7)
ax[1].grid(alpha=.3); ax[1].set_xlabel("cm depuis le centre")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "verif_comptage.png"), dpi=115)
print("-> diagnostic/verif_comptage.png")
