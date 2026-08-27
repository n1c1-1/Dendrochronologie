"""Etape 4 : detection des cernes dans le secteur utile + superposition
de controle sur la photo.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

SECT = (-74.0, -16.0)                 # zone nette + eclairee + cernes lisibles
NTH  = 465                            # 0.125 deg
DEG  = np.linspace(SECT[0], SECT[1], NTH)
TH   = np.radians(DEG)
RHO  = np.arange(70.0, 3150.0, 1.0)
NR   = len(RHO)

def prof(j):
    x = CX + RHO*np.cos(TH[j]); y = CY + RHO*np.sin(TH[j])
    v = map_coordinates(G, [y, x], order=1, mode="constant", cval=np.nan)
    v[(x < 1) | (x >= G.shape[1]-1) | (y < 1) | (y >= G.shape[0]-1)] = np.nan
    return v

RAW = np.stack([prof(j) for j in range(NTH)], axis=1)
WOOD = np.isfinite(RAW) & (RAW > 0.15)

def hp(v, sig=95):
    m = np.isfinite(v) & (v > 0.15)
    if m.sum() < 300: return np.full(len(v), np.nan)
    f = np.interp(np.arange(len(v)), np.flatnonzero(m), v[m])
    d = f - gaussian_filter1d(f, sig)
    d[~m] = np.nan
    return d

DET = np.stack([hp(RAW[:, j]) for j in range(NTH)], axis=1)

# ---------- bord exterieur du bois, par angle ----------
outer = np.full(NTH, np.nan)
for j in range(NTH):
    w = WOOD[:, j]
    k = NR - 1
    while k > 300 and not w[k-120:k].all(): k -= 1
    if k > 300: outer[j] = RHO[k]
outer_s = gaussian_filter1d(np.where(np.isfinite(outer), outer, np.nanmedian(outer)), 15)
print(f"bord exterieur : {np.nanmin(outer_s):.0f} a {np.nanmax(outer_s):.0f} px "
      f"(median {np.nanmedian(outer_s):.0f})")

# ---------- profil moyen ----------
RLIM = 200                                   # on ignore le desordre de la moelle
mask = np.zeros_like(DET, bool)
for j in range(NTH):
    mask[:, j] = (RHO >= RLIM) & (RHO <= outer_s[j] - 40)
Dm = np.where(mask, DET, np.nan)
prof_mean = np.nanmean(Dm, axis=1)
nval = np.isfinite(Dm).sum(axis=1)
prof_mean[nval < NTH*0.35] = np.nan
ok = np.isfinite(prof_mean)
prof_s = np.full(NR, np.nan)
prof_s[ok] = gaussian_filter1d(prof_mean[ok], 3.0)
print(f"profil moyen exploitable : rho {RHO[ok].min():.0f} a {RHO[ok].max():.0f} px, "
      f"contraste {np.nanstd(prof_s):.5f}")

# ---------- detection des minima = limites de cernes ----------
p = np.where(np.isfinite(prof_s), prof_s, 0.0)
sd = np.nanstd(prof_s)
mins, props = find_peaks(-p, prominence=0.35*sd, distance=16)
mins = mins[ok[mins]]
rr = RHO[mins]
print(f"\ncernes detectes : {len(rr)}")
if len(rr) > 2:
    w = np.diff(rr)
    print(f"largeurs (px) : min {w.min():.0f}  med {np.median(w):.0f}  "
          f"moy {w.mean():.0f}  max {w.max():.0f}")

np.save(os.path.join(WORK, "rings_rho.npy"), rr)
np.save(os.path.join(WORK, "prof_mean.npy"), prof_s)
np.save(os.path.join(WORK, "outer.npy"), outer_s)
json.dump({"sect": SECT, "nth": NTH, "rho0": float(RHO[0]), "nr": NR,
           "cx": CX, "cy": CY, "rlim": RLIM},
          open(os.path.join(WORK, "detect.json"), "w"), indent=1)

# ---------- figure : polaire + profil + cernes ----------
fig, ax = plt.subplots(2, 1, figsize=(18, 10), sharex=False,
                       gridspec_kw={"height_ratios": [2, 1]})
v = np.nanpercentile(Dm[300:2400], [2, 98])
ax[0].imshow(DET, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
ax[0].plot(DEG, outer_s, "r-", lw=2, label="bord exterieur")
for k, r0 in enumerate(rr):
    ax[0].axhline(r0, color="#00e5ff", lw=.7, alpha=.85)
ax[0].set_ylim(RHO[-1], RHO[0]); ax[0].legend(loc="lower left")
ax[0].set_title(f"Secteur de mesure {SECT[0]:.0f} a {SECT[1]:.0f} deg — "
                f"{len(rr)} cernes detectes (traits cyan)", fontweight="bold")
ax[0].set_ylabel("rayon (px)"); ax[0].set_xlabel("angle (deg)")

ax[1].plot(RHO, prof_s, lw=1, color="#333")
ax[1].plot(rr, prof_s[mins], "v", color="#c1443c", ms=5)
ax[1].axhline(0, color="k", lw=.5); ax[1].grid(alpha=.3)
ax[1].set_xlabel("rayon depuis la moelle (px)"); ax[1].set_ylabel("signal")
ax[1].set_title("Profil radial moyen du secteur — les creux sont les limites de cernes")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "detection.png"), dpi=100)
print("-> diagnostic/detection.png")

# ---------- superposition sur la photo ----------
im = Image.open(os.path.join(PROJ, "sample", "DSC03721.JPG")).convert("RGB")
d = ImageDraw.Draw(im)
for k, r0 in enumerate(rr):
    pts = [(CX + r0*np.cos(t), CY + r0*np.sin(t)) for t in TH]
    col = (0, 229, 255) if k % 10 else (255, 215, 0)
    d.line(pts, fill=col, width=5 if k % 10 else 9)
d.ellipse([CX-25, CY-25, CX+25, CY+25], outline=(255, 40, 40), width=8)
sc = .26
im.resize((int(im.width*sc), int(im.height*sc)), Image.LANCZOS)\
  .save(os.path.join(DIAG, "cernes_sur_photo.jpg"), quality=93)
print("-> diagnostic/cernes_sur_photo.jpg")
