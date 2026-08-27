"""Detection robuste : profil moyenne sur 3 photos + programmation dynamique.

Le test precedent montre que le signal est reproductible (r=0.88 entre
photos) mais que mon pointage est instable. Deux corrections :
 1. moyenner les profils des 3 photos (bruit divise par ~sqrt(3)) ;
 2. detecter par programmation dynamique en penalisant les variations
    brusques de largeur — un vrai cerne suit un rythme, pas le hasard.

Validation : correlation inter-rayons avec decalage libre.
"""
import os, json, itertools
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.feature import ORB, match_descriptors
from skimage.measure import ransac
from skimage.transform import ProjectiveTransform
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]
STEP = 0.5

def load(n):
    return np.asarray(Image.open(os.path.join(PROJ, "sample", n)), np.float32)[..., 0]/255.

A = load("DSC03721.JPG")
def register(name, K=6):
    B = load(name)
    ex = ORB(n_keypoints=4000, fast_threshold=0.02)
    ex.detect_and_extract(A[::K, ::K]); ka, da = ex.keypoints.copy(), ex.descriptors.copy()
    ex.detect_and_extract(B[::K, ::K]); kb, db = ex.keypoints.copy(), ex.descriptors.copy()
    m = match_descriptors(da, db, cross_check=True, max_ratio=0.85)
    src = kb[m[:, 1]][:, ::-1]*K; dst = ka[m[:, 0]][:, ::-1]*K
    mdl, inl = ransac((src, dst), ProjectiveTransform, min_samples=4,
                      residual_threshold=6, max_trials=4000)
    return B, mdl

PH = {"03721": (A, None)}
for nm in ("DSC03720.JPG", "DSC03719.JPG"):
    B, mdl = register(nm); PH[nm[3:8]] = (B, mdl)
print("photos recalees :", list(PH))

# on garde le secteur ou l'accord entre photos est excellent (>0.9)
RAY = {"R5": (-65., 200, 3260), "R8": (-58., 200, 3280),
       "R6": (-50., 200, 3300), "R7": (-42., 200, 3300),
       "R9": (-46., 200, 3300), "R10": (-62., 200, 3270)}
HW = 45

def strip(img, tf, ang, r0, r1):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, STEP); off = np.arange(-HW, HW+1, 1.)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    if tf is not None:
        P = np.stack([X.ravel(), Y.ravel()], 1); Q = tf.inverse(P)
        X, Y = Q[:, 0].reshape(X.shape), Q[:, 1].reshape(Y.shape)
    return r, map_coordinates(img, [Y, X], order=1, mode="nearest")

def profile(V):
    hp = lambda v: v - gaussian_filter1d(v, 45.0/STEP)
    cols = [hp(V[:, j]) for j in range(V.shape[1])]
    ref = cols[len(cols)//2]; MAX = int(45/STEP)
    acc = np.zeros(len(ref))
    for c in cols:
        a_, b_ = np.nan_to_num(ref), np.nan_to_num(c)
        bb, bs = -2, 0
        for s in range(-MAX, MAX+1, 2):
            y = np.roll(b_, s)
            if a_.std() < 1e-9 or y.std() < 1e-9: continue
            rr = float(np.corrcoef(a_, y)[0, 1])
            if rr > bb: bb, bs = rr, s
        acc += np.roll(c, bs)
    p = acc/V.shape[1]
    rms = np.sqrt(uniform_filter1d(p*p, int(320/STEP))+1e-12)
    return gaussian_filter1d(p/np.maximum(rms, rms.mean()*0.3), 4.0/STEP)

def detect_dp(r, z, wmin=22., wmax=82., lam=0.6):
    """chaine de minima maximisant la profondeur, penalisant les sauts de largeur"""
    cand, _ = find_peaks(-z, prominence=0.10, distance=int(wmin/STEP))
    if len(cand) < 5: return np.array([])
    depth = -z[cand]
    depth = (depth - depth.min())/max(float(depth.max()-depth.min()), 1e-9)
    pos = r[cand]
    n = len(cand)
    NEG = -1e18
    best = np.full(n, NEG); prev = np.full(n, -1, int); prev2 = np.full(n, -1, int)
    # score initial
    best[:] = depth
    order = np.argsort(pos)
    # dp sur (i, j) trop lourd -> approximation : on garde la largeur precedente
    # via un second tableau indexe par le predecesseur immediat
    W = np.full((n,), np.nan)
    for k in order:
        for i in range(k):
            w1 = pos[k]-pos[i]
            if not (wmin <= w1 <= wmax): continue
            pen = 0.0
            if not np.isnan(W[i]):
                pen = lam*abs(np.log(w1/W[i]))
            s = best[i] + depth[k] - pen
            if s > best[k]:
                best[k] = s; prev[k] = i; W[k] = w1
    k = int(np.argmax(best)); chain = []
    while k >= 0:
        chain.append(k); k = prev[k]
    chain = np.array(chain[::-1])
    return pos[chain]

def bpi(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

SER = {}
print(f"\n{'rayon':<5}{'accord photos':>15}{'cernes':>8}{'larg.moy':>10}{'cv largeur':>12}")
fig, axes = plt.subplots(len(RAY), 1, figsize=(18, 2.4*len(RAY)), sharex=True)
for ax, (nom, (ang, r0, r1)) in zip(axes, RAY.items()):
    profs = []
    for key, (img, mdl) in PH.items():
        rr, V = strip(img, mdl, ang, r0, r1)
        profs.append(profile(V))
    P = np.array(profs)
    cross = np.median([np.corrcoef(P[i], P[j])[0, 1]
                       for i, j in itertools.combinations(range(len(P)), 2)])
    z = P.mean(axis=0)
    ring = detect_dp(rr, z)
    w = np.diff(ring)
    SER[nom] = {"angle": ang, "r_ring": ring.tolist(), "widths": w.tolist(),
                "cross_photo": float(cross)}
    print(f"{nom:<5}{cross:>15.2f}{len(ring):>8}{w.mean():>10.1f}"
          f"{w.std()/w.mean():>12.2f}")
    ax.plot(rr, z, lw=.8, color="#333")
    ax.plot(ring, np.interp(ring, rr, z), "v", color="#c1443c", ms=4)
    ax.set_ylabel(f"{nom}\n{ang:.0f}"); ax.grid(alpha=.3)
axes[-1].set_xlabel("rayon (px)")
axes[0].set_title("Profils moyennes sur 3 photos + detection par programmation dynamique",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "detection_dp.png"), dpi=95)

names = list(SER); B = {k: bpi(SER[k]["widths"]) for k in names}
rs = []
print(f"\n=== correlation inter-rayons (decalage libre) ===")
for a, b in itertools.combinations(names, 2):
    x, y = B[a], B[b]; best = -2; bl = 0
    for lag in range(-22, 23):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < 25 or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        c = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
        if c > best: best, bl = c, lag
    rs.append(best); print(f"  {a}-{b}: {best:+.2f} (lag {bl:+d})")
print(f"\n  MEDIANE {np.median(rs):.2f}"
      f"   (avant : 0.36-0.41 | hasard : 0.40 | objectif : > 0.55)")
json.dump(SER, open(os.path.join(WORK, "series_dp.json"), "w"), indent=1)
print("-> diagnostic/detection_dp.png")
