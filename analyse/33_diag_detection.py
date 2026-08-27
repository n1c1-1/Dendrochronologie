"""Diagnostic : combien de candidats, et que donne la detection simple
sur les profils moyennes sur 3 photos ?"""
import os, json, itertools, pickle
import numpy as np
from PIL import Image
from skimage.feature import ORB, match_descriptors
from skimage.measure import ransac
from skimage.transform import ProjectiveTransform
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail")
J = json.load(open(os.path.join(WORK, "pith.json"))); CX, CY = J["cx"], J["cy"]
STEP = 0.5; HW = 45
CACHE = os.path.join(WORK, "profils_3photos.pkl")

RAY = {"A": -70., "B": -66., "C": -62., "D": -58., "E": -54.,
       "F": -50., "G": -46., "H": -42.}
R0, R1 = 200., 3260.

if not os.path.exists(CACHE):
    def load(n):
        return np.asarray(Image.open(os.path.join(PROJ, "sample", n)),
                          np.float32)[..., 0]/255.
    A = load("DSC03721.JPG"); PH = {"03721": (A, None)}
    for nm in ("DSC03720.JPG", "DSC03719.JPG"):
        B = load(nm); K = 6
        ex = ORB(n_keypoints=4000, fast_threshold=0.02)
        ex.detect_and_extract(A[::K, ::K]); ka, da = ex.keypoints.copy(), ex.descriptors.copy()
        ex.detect_and_extract(B[::K, ::K]); kb, db = ex.keypoints.copy(), ex.descriptors.copy()
        m = match_descriptors(da, db, cross_check=True, max_ratio=0.85)
        mdl, _ = ransac((kb[m[:, 1]][:, ::-1]*K, ka[m[:, 0]][:, ::-1]*K),
                        ProjectiveTransform, min_samples=4,
                        residual_threshold=6, max_trials=4000)
        PH[nm[3:8]] = (B, mdl)
    def strip(img, tf, ang):
        t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)])
        n = np.array([-u[1], u[0]])
        r = np.arange(R0, R1, STEP); off = np.arange(-HW, HW+1, 1.)
        X = CX + r[:, None]*u[0] + off[None, :]*n[0]
        Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
        if tf is not None:
            P = np.stack([X.ravel(), Y.ravel()], 1); Q = tf.inverse(P)
            X, Y = Q[:, 0].reshape(X.shape), Q[:, 1].reshape(Y.shape)
        return r, map_coordinates(img, [Y, X], order=1, mode="nearest")
    def prof(V):
        hp = lambda v: v - gaussian_filter1d(v, 45.0/STEP)
        cols = [hp(V[:, j]) for j in range(V.shape[1])]
        ref = cols[len(cols)//2]; MAX = int(45/STEP); acc = np.zeros(len(ref))
        for c in cols:
            a_, b_ = np.nan_to_num(ref), np.nan_to_num(c); bb, bs = -2, 0
            for s in range(-MAX, MAX+1, 2):
                y = np.roll(b_, s)
                if a_.std() < 1e-9 or y.std() < 1e-9: continue
                rr = float(np.corrcoef(a_, y)[0, 1])
                if rr > bb: bb, bs = rr, s
            acc += np.roll(c, bs)
        return acc/V.shape[1]
    DATA = {}
    for nom, ang in RAY.items():
        ps = []
        for key, (img, mdl) in PH.items():
            r, V = strip(img, mdl, ang); ps.append(prof(V))
        DATA[nom] = (r, np.array(ps))
        print(f"{nom} ({ang:.0f} deg) profils calcules")
    pickle.dump(DATA, open(CACHE, "wb"))
DATA = pickle.load(open(CACHE, "rb"))
print("profils charges :", list(DATA))

def norm(p):
    rms = np.sqrt(uniform_filter1d(p*p, int(320/STEP))+1e-12)
    return p/np.maximum(rms, rms.mean()*0.3)

def bpi(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

def inter_corr(SER, minn=25):
    names = [k for k in SER if len(SER[k]) >= minn+3]
    if len(names) < 2: return np.nan, 0
    B = {k: bpi(np.diff(SER[k])) for k in names}
    rs = []
    for a, b in itertools.combinations(names, 2):
        x, y = B[a], B[b]; best = -2
        for lag in range(-22, 23):
            xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
            n = min(len(xi), len(yi))
            if n < minn or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
            c = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
            best = max(best, c)
        if best > -2: rs.append(best)
    return (np.median(rs) if rs else np.nan), len(rs)

print(f"\n{'lissage':>8}{'promin.':>9}{'dist':>6}{'cernes (min-max)':>20}"
      f"{'larg.moy':>10}{'r inter-rayons':>16}")
BEST = None
for sm in (2.0, 4.0, 6.0, 8.0):
    for prom in (0.25, 0.40, 0.55, 0.70):
        for dmin in (18, 24, 30):
            SER = {}
            for nom, (r, P) in DATA.items():
                z = gaussian_filter1d(norm(P.mean(axis=0)), sm/STEP)
                m, _ = find_peaks(-z, prominence=prom, distance=int(dmin/STEP))
                SER[nom] = r[m]
            ns = [len(v) for v in SER.values()]
            wm = np.mean([np.mean(np.diff(v)) for v in SER.values() if len(v) > 2])
            rc, npair = inter_corr(SER)
            flag = ""
            if np.isfinite(rc) and 45 <= wm <= 75 and min(ns) >= 30:
                if BEST is None or rc > BEST[0]:
                    BEST = (rc, sm, prom, dmin, dict(SER)); flag = "  <--"
            print(f"{sm:>8.1f}{prom:>9.2f}{dmin:>6}{f'{min(ns)}-{max(ns)}':>20}"
                  f"{wm:>10.1f}{rc:>16.2f}{flag}")

if BEST:
    rc, sm, prom, dmin, SER = BEST
    print(f"\nMEILLEUR : lissage {sm}, prominence {prom}, distance {dmin}"
          f"  ->  r inter-rayons = {rc:.2f}")
    print(f"  cernes : {[len(v) for v in SER.values()]}")
    json.dump({k: v.tolist() for k, v in SER.items()},
              open(os.path.join(WORK, "series_best.json"), "w"))
else:
    print("\naucune configuration plausible")
