"""Poutre 3 : preparation du rayon poncé pour edition manuelle.

- developpe les 4 RAW, recale sur DSC03738 (appareil fixe)
- fusionne les 3 eclairages (selection locale de la meilleure vue)
- detecte la regle : droite, echelle px/cm, origine a la graduation 16 (= moelle)
- extrait le ruban le long du rayon, contraste renforce
- pre-detecte les cernes
Sortie : travail4/rayon.npz + diagnostic/rayon_apercu.png
"""
import os, glob, json
import numpy as np
import rawpy
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, map_coordinates,
                           uniform_filter1d, shift as ndshift)
from scipy.signal import find_peaks
from skimage.registration import phase_cross_correlation

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJ, "sample03")
WORK = os.path.join(PROJ, "travail4"); os.makedirs(WORK, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic")

# ---------- 1. developpement ----------
def dev(p):
    with rawpy.imread(p) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    g = rgb[..., 0].astype(np.float32)/65535.        # canal rouge
    lo, hi = np.percentile(g, [0.5, 99.5])
    return np.clip((g-lo)/(hi-lo), 0, 1)

cache = os.path.join(WORK, "stack.npy")
if not os.path.exists(cache):
    names = ["DSC03738", "DSC03739", "DSC03740", "DSC03741"]
    A = [dev(os.path.join(SRC, n+".ARW")) for n in names]
    ref = A[0]
    box = (slice(1500, 4200), slice(2500, 7500))
    out = [ref]
    for k, g in enumerate(A[1:], 1):
        sh, _, _ = phase_cross_correlation(ref[box], g[box], upsample_factor=10)
        print(f"  {names[k]} : decalage {sh[0]:+.2f}, {sh[1]:+.2f} px")
        out.append(ndshift(g, np.array(sh), order=1, mode="nearest")
                   if np.abs(sh).max() > 0.1 else g)
    np.save(cache, np.array(out, np.float32))
A = np.load(cache)
REGLE, LIGHTS = A[0], A[1:]
H, W = REGLE.shape
print("images :", A.shape)

# ---------- 2. fusion des 3 eclairages ----------
HP = np.array([a - gaussian_filter(a, 12.0) for a in LIGHTS])
E = np.array([gaussian_filter(h*h, 40) for h in HP])
sel = np.argmax(E, axis=0)
FUS = np.take_along_axis(HP, sel[None], 0)[0]
G = np.clip(gaussian_filter(LIGHTS.mean(axis=0), 12.0) + FUS, 0, 1)
def hfe(x, b=(slice(3000, 4400), slice(3200, 7000))):
    return float((x-gaussian_filter(x, 12.0))[b].std())
print(f"contraste : vues {[round(hfe(x),4) for x in LIGHTS]} | "
      f"fusion {hfe(G):.4f} | part des vues "
      f"{[f'{100*(sel==k).mean():.0f}%' for k in range(3)]}")
np.save(os.path.join(WORK, "gray.npy"), G.astype(np.float32))

# ---------- 3. geometrie de la regle (sur DSC03738) ----------
# la regle est la bande tres claire ; on suit son bord SUPERIEUR
band = REGLE[3900:5200, 1500:7800]
bright = gaussian_filter(band, 9) > 0.55
top = np.full(band.shape[1], np.nan)
for j in range(band.shape[1]):
    idx = np.flatnonzero(bright[:, j])
    if idx.size > 150: top[j] = idx[0]
ok = np.isfinite(top)
xs = np.flatnonzero(ok) + 1500
ys = top[ok] + 3900
cf = np.polyfit(xs, ys, 1)
ang = np.degrees(np.arctan(cf[0]))
print(f"\nbord superieur de la regle : y = {cf[0]:.5f} x + {cf[1]:.1f}   "
      f"(pente {ang:.2f} deg, {ok.sum()} points)")

# graduations : le long d'une ligne juste SOUS le bord superieur
u = np.array([1.0, cf[0]]); u /= np.linalg.norm(u)
n = np.array([-u[1], u[0]])                       # normale (vers le bas si u vers +x)
t = np.arange(0, 6300, 1.0)
P0 = np.array([1550.0, cf[0]*1550+cf[1]])
prof = []
for d in (55, 75, 95):
    X = P0[0] + t*u[0] + d*n[0]; Y = P0[1] + t*u[1] + d*n[1]
    prof.append(map_coordinates(REGLE, [Y, X], order=1, mode="nearest"))
# Calibration ancree sur la lecture directe des graduations numerotees.
# Verifiee deux fois : (a) "15" a x=2680 et "21" a x=5650 natif -> 6 cm sur 2975 px ;
# (b) le bois s'arrete vers la graduation 26.5, soit 10.5 cm depuis 16 — ce que
#     donne bien cette echelle.
PXCM = 495.8
X15, X21 = 2680.0, 5650.0
PXCM = float(np.hypot(X21-X15, cf[0]*(X21-X15))/6.0)
X16 = X15 + PXCM*np.hypot(1.0, cf[0])**-1 * 1.0 * 0  # place-holder, calcul ci-dessous
X16 = X15 + (X21-X15)/6.0                            # une graduation apres 15
t16 = float((X16 - P0[0])/u[0])
print(f"echelle (graduations 15->21) : {PXCM:.1f} px/cm  ({PXCM/10:.2f} px/mm)")
print(f"origine (graduation 16 = moelle) : x={X16:.0f} natif, "
      f"t = {t16:.0f} px le long de la regle")

json.dump({"a": float(cf[0]), "b": float(cf[1]), "angle_deg": float(ang),
           "px_par_cm": PXCM, "t16": float(t16),
           "P0": P0.tolist(), "u": u.tolist(), "n": n.tolist()},
          open(os.path.join(WORK, "regle.json"), "w"), indent=1)

# ---------- 4. ruban le long du rayon ----------
# Le bord superieur de la regle EST la ligne de mesure : elle passe par la moelle
# a la graduation 16. On echantillonne donc une bande CENTREE sur cette ligne
# (la regle a ete retiree pour DSC03739-41, le bois est visible dessous).
OFFSETS = np.arange(-135, 136, 1.0)
TT = np.arange(t16 - 0.6*PXCM, t16+6100, 1.0)   # on demarre un peu avant la moelle
X = P0[0] + TT[:, None]*u[0] + OFFSETS[None, :]*n[0]
Y = P0[1] + TT[:, None]*u[1] + OFFSETS[None, :]*n[1]
inb = (X > 2) & (X < W-3) & (Y > 2) & (Y < H-3)
YC, XC = np.clip(Y, 0, H-1), np.clip(X, 0, W-1)

def echantillonne(src):
    return np.where(inb, map_coordinates(src, [YC, XC], order=1), np.nan).T

V = echantillonne(G)                                   # fusion (reference)
VS = [echantillonne(L) for L in LIGHTS]                # les 3 eclairages d'origine
CM = (TT - t16)/PXCM
print(f"ruban : {V.shape}  ->  0 a {CM[-1]:.1f} cm depuis la moelle")

# ---------- 5. contraste ----------
def rehausse(V):
    x = np.nan_to_num(V, nan=np.nanmean(V))
    x = x - gaussian_filter(x, (60, 60))              # retire l'eclairage
    x = gaussian_filter(x, (1.2, 1.2))
    lo, hi = np.percentile(x, [1.0, 99.0])
    return np.clip((x-lo)/(hi-lo), 0, 1)
VE = rehausse(V)
VES = [rehausse(x) for x in VS]

# fin du bois : le fond est lisse, le bois est texture
tex = gaussian_filter1d(np.nanstd(VE - gaussian_filter(VE, (0, 40)), axis=0),
                        int(PXCM/10*3))
seuil = 0.45*np.median(tex[:int(4*PXCM)])
k = len(tex)-1
while k > int(3*PXCM) and not (tex[k-int(PXCM/2):k] < seuil).all(): k -= 1
FIN_BOIS = float(CM[k]) if k > int(3*PXCM) else float(CM[-1])
print(f"fin du bois detectee a {FIN_BOIS:.2f} cm de la moelle")

# ---------- 6. pre-detection ----------
PXMM = PXCM/10.0
p = np.nanmean(VE, axis=0)
p = p - gaussian_filter1d(p, int(6*PXMM))            # passe-haut a ~6 mm
rms = np.sqrt(uniform_filter1d(p*p, int(25*PXMM))+1e-12)
z = gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), 0.15*PXMM)
DMIN = int(0.55*PXMM)                                # aucun cerne sous 0.55 mm
pk, _ = find_peaks(-z, prominence=0.35, distance=DMIN)
pk = pk[CM[pk] <= FIN_BOIS]
print(f"pre-detection : {len(pk)} cernes sur {FIN_BOIS:.1f} cm, ecart median "
      f"{np.median(np.diff(CM[pk]))*10:.2f} mm")

np.savez_compressed(os.path.join(WORK, "rayon.npz"),
                    img=(VE*255).astype(np.uint8),
                    img1=(VES[0]*255).astype(np.uint8),
                    img2=(VES[1]*255).astype(np.uint8),
                    img3=(VES[2]*255).astype(np.uint8),
                    cm=CM.astype(np.float32),
                    profil=z.astype(np.float32), pre=pk.astype(np.int32),
                    px_par_cm=PXCM)
print(f"-> travail4/rayon.npz")

fig, ax = plt.subplots(2, 1, figsize=(19, 6), sharex=True,
                       gridspec_kw={"height_ratios": [2, 1]})
ax[0].imshow(VE, aspect="auto", cmap="gray", extent=[CM[0], CM[-1], 0, VE.shape[0]])
for k in pk: ax[0].axvline(CM[k], color="#ff3b30", lw=.7, alpha=.8)
ax[0].set_yticks([]); ax[0].set_title(
    f"Rayon poncé — {len(pk)} cernes pre-detectes  ({PXCM:.0f} px/cm)", fontweight="bold")
ax[1].plot(CM, z, lw=.7); ax[1].plot(CM[pk], z[pk], "rv", ms=3)
ax[1].set_xlabel("distance depuis la moelle (cm)"); ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "rayon_apercu.png"), dpi=110)
print("-> diagnostic/rayon_apercu.png")
