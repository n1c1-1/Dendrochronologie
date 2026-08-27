"""Detection par CHAINAGE : un cerne est une courbe continue sur le secteur.

Jusqu'ici je detectais des pics sur un profil moyen — un pic isole peut
etre une strie de scie. Ici je detecte les minima angle par angle, puis je
les chaine d'un angle au suivant. Seules les structures qui traversent
tout le secteur sont retenues : c'est la definition d'un cerne.
"""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json"))); CX, CY = J["cx"], J["cy"]

SECT = (-76.0, -38.0)
NTH  = 77                        # 0.5 deg : moins de colonnes = moins de ruptures
DEG  = np.linspace(*SECT, NTH); TH = np.radians(DEG)
RHO  = np.arange(200.0, 3260.0, 1.0); NR = len(RHO)

X = CX + RHO[:, None]*np.cos(TH)[None, :]
Y = CY + RHO[:, None]*np.sin(TH)[None, :]
P = map_coordinates(G, [Y, X], order=1, mode="nearest")
print("polaire :", P.shape)

D = P - gaussian_filter1d(P, 45.0, axis=0)
rms = np.sqrt(uniform_filter1d(D*D, 320, axis=0)+1e-12)
Z = gaussian_filter1d(D/np.maximum(rms, rms.mean()*0.3), 2.0, axis=0)

# minima par colonne angulaire : plus selectif
PROM = 0.55
COLS = []
for j in range(NTH):
    m, pr = find_peaks(-Z[:, j], prominence=PROM, distance=22)
    COLS.append((RHO[m]-RHO[0], pr["prominences"]))
print(f"minima par colonne (prominence {PROM}) : "
      f"median {np.median([len(c[0]) for c in COLS]):.0f}")

# chainage avec TOLERANCE AUX TROUS et prediction lineaire
TOL, GAPMAX = 16.0, 5
mid = NTH//2
chains = []
for r0 in COLS[mid][0]:
    ch = {mid: float(r0)}
    for direction in (1, -1):
        cur, slope, gap, j = float(r0), 0.0, 0, mid
        while True:
            j += direction
            if j < 0 or j >= NTH: break
            pred = cur + slope*direction
            cand = COLS[j][0]
            hit = False
            if len(cand):
                d = np.abs(cand-pred); i = int(np.argmin(d))
                if d[i] <= TOL:
                    new = float(cand[i])
                    slope = 0.6*slope + 0.4*(new-cur)*direction
                    cur = new; ch[j] = cur; gap = 0; hit = True
            if not hit:
                gap += 1
                if gap > GAPMAX: break
                cur = pred                       # on avance a l'aveugle
    chains.append(ch)

span = np.array([len(c)/NTH for c in chains])
print(f"\nchaines : {len(chains)}")
for s in (0.3, 0.5, 0.7, 0.9, 0.99):
    print(f"  couvrant >= {100*s:>3.0f} % du secteur : {(span >= s).sum()}")

KEEP = 0.70
sel = [c for c, s in zip(chains, span) if s >= KEEP]
sel.sort(key=lambda c: c[mid])
print(f"\n-> {len(sel)} cernes retenus (courbes couvrant >= {100*KEEP:.0f} % du secteur)")

# elimination des doublons (deux chaines qui se rejoignent)
final = []
for c in sel:
    if final and abs(c[mid]-final[-1][mid]) < 14: continue
    final.append(c)
print(f"-> {len(final)} apres fusion des doublons")

rr = np.array([c[mid] for c in final])
w = np.diff(rr)
print(f"   largeurs : min {w.min():.0f}  med {np.median(w):.0f}  "
      f"moy {w.mean():.0f}  max {w.max():.0f}")

# ---- controle : la meme detection sur des sous-secteurs distincts ----
def series_at(col):
    out = []
    for c in final:
        if col in c: out.append(c[col])
    return np.array(sorted(out))

def bpi(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

COLTEST = [int(NTH*f) for f in (0.12, 0.30, 0.50, 0.70, 0.88)]
S = {}
for c in COLTEST:
    s = series_at(c)
    if len(s) > 20: S[f"{DEG[c]:.0f}deg"] = s
print(f"\nseries extraites aux angles {list(S)}")
print(f"  nb de cernes : {[len(v) for v in S.values()]}")

rs = []
for a, b in itertools.combinations(S, 2):
    x, y = bpi(np.diff(S[a])), bpi(np.diff(S[b]))
    n = min(len(x), len(y))
    if n < 20: continue
    rs.append(float(np.corrcoef(x[:n], y[:n])[0, 1]))
if rs:
    print(f"  correlation entre angles (memes cernes chaines) : "
          f"mediane {np.median(rs):.2f}  -> doit etre tres elevee par construction")

np.save(os.path.join(WORK, "chained_rings.npy"), rr)
json.dump({"deg_mid": float(DEG[mid]), "rings": rr.tolist(),
           "widths": w.tolist(), "n": len(rr)},
          open(os.path.join(WORK, "series_chain.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(18, 11),
                       gridspec_kw={"height_ratios": [2.2, 1]})
v = np.nanpercentile(Z, [3, 97])
ax[0].imshow(Z, aspect="auto", cmap="gray", vmin=v[0], vmax=v[1],
             extent=[SECT[0], SECT[1], RHO[-1], RHO[0]])
for c in final:
    js = sorted(c); ax[0].plot(DEG[js], [c[j] for j in js], lw=1.3, color="#00e5ff")
ax[0].set_ylabel("rayon (px)"); ax[0].set_xlabel("angle (deg)")
ax[0].set_title(f"Cernes chaines : {len(final)} courbes traversant le secteur",
                fontweight="bold")
ax[1].plot(rr[1:], w, "o-", ms=3, lw=1)
ax[1].set_xlabel("rayon (px)"); ax[1].set_ylabel("largeur (px)")
ax[1].grid(alpha=.3); ax[1].set_title("Largeurs de cernes obtenues")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "chainage.png"), dpi=100)
print("-> diagnostic/chainage.png")
