"""Separer les vraies structures concentriques des stries de scie.

Un cerne, vu en polaire autour de la moelle, est une courbe a rayon
quasi constant (horizontale). Une strie de tronconneuse traverse en
diagonale. On chaine, puis on trie sur la pente.
"""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json"))); CX, CY = J["cx"], J["cy"]

SECT = (-78.0, -36.0); NTH = 85
DEG = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO = np.arange(200.0, 3200.0, 1.0)
X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="nearest")
D = P - gaussian_filter1d(P, 45.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 320, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 2.0, axis=0)

COLS = [find_peaks(-Z[:, j], prominence=0.45, distance=20)[0] for j in range(NTH)]
mid = NTH//2

def chain_from(j0, r0, tol=18.0, gapmax=6):
    ch = {j0: float(r0)}
    for dr in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, j0
        while True:
            j += dr
            if j < 0 or j >= NTH: break
            pred = cur + slope*dr
            cand = RHO[COLS[j]] - RHO[0] if len(COLS[j]) else np.array([])
            ok = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= tol:
                    new = float(cand[i]); slope = 0.6*slope + 0.4*(new-cur)*dr
                    cur = new; ch[j] = cur; gap = 0; ok = True
            if not ok:
                gap += 1
                if gap > gapmax: break
                cur = pred
    return ch

chains = [chain_from(mid, r) for r in RHO[COLS[mid]]-RHO[0]]
# on complete avec des chaines demarrees ailleurs (cernes absents au centre)
for j0 in (int(NTH*0.2), int(NTH*0.8)):
    for r in RHO[COLS[j0]]-RHO[0]:
        chains.append(chain_from(j0, r))

res = []
for c in chains:
    js = np.array(sorted(c)); rs = np.array([c[j] for j in js])
    if len(js) < NTH*0.6: continue
    span = (js.max()-js.min())/(NTH-1)
    if span < 0.75: continue
    # pente en px de rayon par degre
    A = np.polyfit(DEG[js], rs, 1)
    pente = abs(A[0])
    resid = np.std(rs - np.polyval(A, DEG[js]))
    res.append({"r_mid": float(np.interp(DEG[mid], DEG[js], rs)),
                "pente": float(pente), "resid": float(resid),
                "span": float(span), "n": len(js)})

res.sort(key=lambda d: d["r_mid"])
# fusion des doublons
fin = []
for d in res:
    if fin and abs(d["r_mid"]-fin[-1]["r_mid"]) < 15:
        if d["pente"] < fin[-1]["pente"]: fin[-1] = d
        continue
    fin.append(d)

pentes = np.array([d["pente"] for d in fin])
print(f"structures continues (>=75 % du secteur) : {len(fin)}")
print(f"pente (px de rayon par degre) : median {np.median(pentes):.1f}, "
      f"min {pentes.min():.1f}, max {pentes.max():.1f}")
print("\nune strie de scie traverse en diagonale (forte pente) ;")
print("un cerne reste a rayon ~constant (faible pente).\n")
for seuil in (2, 4, 6, 10, 20):
    k = [d for d in fin if d["pente"] < seuil]
    if len(k) > 2:
        w = np.diff([d["r_mid"] for d in k])
        print(f"  pente < {seuil:>2} px/deg : {len(k):>3} structures, "
              f"ecart median {np.median(w):>5.0f} px, "
              f"cv {np.std(w)/np.mean(w):.2f}")
    else:
        print(f"  pente < {seuil:>2} px/deg : {len(k):>3} structures")

SEUIL = 4
keep = [d for d in fin if d["pente"] < SEUIL]
rr = np.array([d["r_mid"] for d in keep])
print(f"\n=> {len(keep)} structures reellement concentriques")
if len(rr) > 3:
    w = np.diff(rr)
    print(f"   ecarts : min {w.min():.0f}  med {np.median(w):.0f}  max {w.max():.0f}")
    print(f"   si c'etaient les cernes : {len(rr)} cernes sur "
          f"{rr.max()-rr.min():.0f} px, soit {np.median(w)/48:.2f} mm par cerne")
json.dump({"rings": rr.tolist(), "all": fin},
          open(os.path.join(WORK, "series_horiz.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(18, 11),
                       gridspec_kw={"height_ratios": [2.4, 1]})
v = np.nanpercentile(Z, [3, 97])
ax[0].imshow(Z, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
for c in chains:
    js = np.array(sorted(c))
    if len(js) < NTH*0.6: continue
    rs = np.array([c[j] for j in js]) + RHO[0]
    p = abs(np.polyfit(DEG[js], rs, 1)[0])
    ax[0].plot(DEG[js], rs, lw=1.4,
               color="#00e5ff" if p < SEUIL else "#ff9f0a",
               alpha=.95 if p < SEUIL else .45)
ax[0].set_ylabel("rayon (px)"); ax[0].set_xlabel("angle (deg)")
ax[0].set_title(f"CYAN = structures concentriques ({len(keep)}) = candidats cernes  |  "
                f"ORANGE = diagonales = stries de tronconneuse", fontweight="bold")
ax[1].hist(pentes, bins=40, color="#3b6ea5")
ax[1].axvline(SEUIL, color="#c1443c", lw=2, label=f"seuil {SEUIL} px/deg")
ax[1].set_xlabel("pente (px de rayon par degre)"); ax[1].legend()
ax[1].set_title("Distribution des pentes : les cernes sont a gauche")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "horizontalite.png"), dpi=100)
print("-> diagnostic/horizontalite.png")
