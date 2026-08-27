"""Etape 2 : inspection fine du deroule polaire et choix des secteurs de mesure."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, gaussian_filter, map_coordinates

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

RMIN, RMAX, NTH = 60, 3150, 2880          # 0.125 deg
TH = np.linspace(-np.pi, np.pi, NTH, endpoint=False)
r = np.arange(RMIN, RMAX)

def polar(cx, cy):
    rr, tt = np.meshgrid(r, TH, indexing="ij")
    return map_coordinates(G, [cy + rr*np.sin(tt), cx + rr*np.cos(tt)],
                           order=1, mode="constant", cval=np.nan)

P = polar(CX, CY)
np.save(os.path.join(WORK, "polar_hi.npy"), P.astype(np.float32))

# detrendage adapte : sigma ~ 3x l'espacement des cernes (~43 px)
SIG = 130
def detrend(P, sig=SIG):
    out = np.full_like(P, np.nan)
    for j in range(P.shape[1]):
        c = P[:, j]; m = np.isfinite(c)
        if m.sum() < 100: continue
        f = np.interp(np.arange(len(c)), np.flatnonzero(m), c[m])
        d = f - gaussian_filter1d(f, sig)
        d[~m] = np.nan
        out[:, j] = d
    return out

D = detrend(P)
np.save(os.path.join(WORK, "polar_det_hi.npy"), D.astype(np.float32))

# masque : bois valide = pixel fini et pas trop sombre (ombre/fond)
valid = np.isfinite(P) & (gaussian_filter(np.nan_to_num(P, nan=0.0), 12) > 0.16)

# rayon exterieur du bois pour chaque angle
outer = np.full(NTH, np.nan)
for j in range(NTH):
    idx = np.flatnonzero(valid[:, j])
    if idx.size > 200:
        # dernier rayon avec au moins 150 px valides consecutifs avant lui
        k = idx[-1]
        while k > 200 and not valid[k-150:k, j].all(): k -= 1
        outer[j] = r[k] if k > 200 else np.nan

# qualite du signal cerne par tranche angulaire de 5 deg
print(f"{'secteur':<14}{'r_ext':>7}{'contraste':>11}{'nettete':>10}  qualite")
qual = []
for a in range(-180, 180, 5):
    sel = (np.degrees(TH) >= a) & (np.degrees(TH) < a+5)
    sub = D[:, sel]
    ro = np.nanmedian(outer[sel])
    if not np.isfinite(ro) or ro < 1200:
        qual.append((a, ro, 0, 0)); continue
    lim = int(ro - RMIN)
    band = sub[100:lim-60]
    prof = np.nanmean(band, axis=1)
    contr = np.nanstd(prof)
    # nettete = energie haute frequence
    hf = np.nanstd(prof - gaussian_filter1d(np.nan_to_num(prof), 8))
    qual.append((a, ro, contr, hf))
qual.sort(key=lambda x: -x[2])
for a, ro, c, hf in qual[:14]:
    print(f"{a:>4} a {a+5:<7}{ro:>7.0f}{c:>11.4f}{hf:>10.4f}  {'***' if c>0.012 else '**' if c>0.008 else '*'}")

# figure : zoom sur le secteur utile
fig, ax = plt.subplots(2, 1, figsize=(18, 11))
s0, s1 = -130, 0
sel = (np.degrees(TH) >= s0) & (np.degrees(TH) <= s1)
v = np.nanpercentile(D[:, sel], [1.5, 98.5])
ax[0].imshow(D[:, sel], aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[s0, s1, RMAX, RMIN])
ax[0].plot(np.degrees(TH[sel]), outer[sel], "r-", lw=1.5, label="bord exterieur du bois")
ax[0].legend(loc="lower left")
ax[0].set_title(f"Deroule polaire detrende (sigma={SIG}) — secteur utile. "
                f"Les cernes = bandes sombres", fontweight="bold")
ax[0].set_ylabel("rayon depuis la moelle (px)")

# profils de 3 sous-secteurs candidats
CAND = [(-105, -95), (-75, -65), (-45, -35)]
for (a, b) in CAND:
    m = (np.degrees(TH) >= a) & (np.degrees(TH) <= b)
    prof = np.nanmean(D[:, m], axis=1)
    ax[1].plot(r, gaussian_filter1d(np.nan_to_num(prof), 2.5), lw=1,
               label=f"secteur {a} a {b} deg")
ax[1].legend(); ax[1].set_xlabel("rayon (px)"); ax[1].set_ylabel("signal detrende")
ax[1].set_title("Profils radiaux moyens de trois sous-secteurs")
ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "secteurs.png"), dpi=100)
np.save(os.path.join(WORK, "outer.npy"), outer)
print("-> diagnostic/secteurs.png")
