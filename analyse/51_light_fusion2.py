"""Fusion des 3 eclairages par selection locale de la meilleure vue,
puis deroule polaire de controle."""
import os, glob, json
import numpy as np
import rawpy
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, uniform_filter,
                           shift as ndshift, map_coordinates, uniform_filter1d)
from skimage.registration import phase_cross_correlation
from skimage.exposure import equalize_adapthist

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(PROJ, "sample02", "light")
WORK = os.path.join(PROJ, "travail3"); os.makedirs(WORK, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic")

GS = []
for f in sorted(glob.glob(os.path.join(SRC, "*.ARW"))):
    with rawpy.imread(f) as raw:
        rgb = raw.postprocess(output_bps=16, use_camera_wb=True,
                              no_auto_bright=True, gamma=(2.222, 4.5))
    g = rgb[..., 0].astype(np.float32)/65535.
    lo, hi = np.percentile(g, [0.5, 99.5])
    GS.append(np.clip((g-lo)/(hi-lo), 0, 1))

box = (slice(1800, 4800), slice(3000, 6800))
ref = GS[0][box]; A = [GS[0]]
for g in GS[1:]:
    sh, _, _ = phase_cross_correlation(ref, g[box], upsample_factor=20)
    A.append(ndshift(g, np.array(sh), order=1, mode="nearest"))
A = np.array(A)

HP = np.array([a - gaussian_filter(a, 14.0) for a in A])
# energie locale lissee -> selection spatialement coherente de la meilleure vue
E = np.array([gaussian_filter(h*h, 45) for h in HP])
sel = np.argmax(E, axis=0)
FUS = np.take_along_axis(HP, sel[None], 0)[0]
BASE = gaussian_filter(A.mean(axis=0), 14.0)
G = np.clip(BASE + FUS, 0, 1)
np.save(os.path.join(WORK, "gray.npy"), G.astype(np.float32))

def hfe(x): return float((x-gaussian_filter(x, 14.0))[box].std())
print("contraste cerne :")
for k in range(3): print(f"   vue {k} : {hfe(A[k]):.4f}")
print(f"   moyenne simple : {hfe(A.mean(axis=0)):.4f}")
print(f"   FUSION (selection locale) : {hfe(G):.4f}")
print("   part de chaque vue :", [f"{100*(sel==k).mean():.0f} %" for k in range(3)])

# ---- moelle : maximisation du contraste du profil empile ----
def prof_set(cx, cy, a0=-172, a1=-8, na=83, rmax=2400):
    r = np.arange(180.0, rmax, 2.0); out = []
    for t in np.radians(np.linspace(a0, a1, na)):
        X = cx + r*np.cos(t); Y = cy + r*np.sin(t)
        v = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
        m = np.isfinite(v) & (v > 0.05)
        if m.sum() < len(r)*0.85: continue
        f = np.interp(np.arange(len(r)), np.flatnonzero(m), v[m])
        out.append(f - gaussian_filter1d(f, 22.0))
    return np.array(out) if len(out) > na*0.5 else None

def score(cx, cy):
    S = prof_set(cx, cy)
    if S is None: return -1.0
    return float(np.nanmean(S, axis=0).std())

CX, CY = 4465.0, 4988.0
best = (score(CX, CY), CX, CY)
print(f"\nmoelle depart ({CX:.0f},{CY:.0f}) score {best[0]:.5f}")
for step in (120, 50, 20, 8):
    imp = True
    while imp:
        imp = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                if dx == dy == 0: continue
                s = score(best[1]+dx, best[2]+dy)
                if s > best[0]: best = (s, best[1]+dx, best[2]+dy); imp = True
    print(f"  pas {step:>3} -> ({best[1]:.0f},{best[2]:.0f})  {best[0]:.5f}")
_, CX, CY = best
print(f"MOELLE : ({CX:.0f}, {CY:.0f})")
json.dump({"cx": CX, "cy": CY}, open(os.path.join(WORK, "pith.json"), "w"))

# ---- deroule polaire de controle ----
SECT = (-178.0, -2.0); NTH = 353
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(150.0, 3600.0, 1.0)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
D = np.nan_to_num(P) - gaussian_filter1d(np.nan_to_num(P), 30.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 220, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 1.8, axis=0)
np.save(os.path.join(WORK, "Z.npy"), Z.astype(np.float32))
json.dump({"sect": SECT, "nth": NTH, "rho0": 150.0, "nr": len(RHO)},
          open(os.path.join(WORK, "polar.json"), "w"))

fig, ax = plt.subplots(figsize=(19, 8))
v = np.nanpercentile(Z, [3, 97])
ax.imshow(Z, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
          extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
ax.set_xlabel("angle (deg)"); ax.set_ylabel("rayon (px)")
ax.set_title(f"Fusion 3 eclairages — deroule polaire, moelle ({CX:.0f},{CY:.0f})",
             fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "light_polaire.png"), dpi=100)
Image.fromarray((equalize_adapthist(G[::4, ::4], kernel_size=(120, 120),
                                    clip_limit=0.015)*255).astype(np.uint8)) \
     .save(os.path.join(DIAG, "light_fusion.png"))
print("-> diagnostic/light_polaire.png + light_fusion.png")
