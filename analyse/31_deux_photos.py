"""TEST DECISIF : le meme rayon physique, mesure sur DEUX photos differentes.

Si mes detections correspondent a de vrais cernes, les deux series doivent
se superposer presque parfaitement (meme bois, meme rayon). Si elles
divergent, je detecte du bruit propre a chaque image, et aucune
amelioration de geometrie ne sauvera la mesure.

Recalage de DSC03720 sur DSC03721 par points d'interet + homographie.
"""
import os, json, itertools
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.feature import ORB, match_descriptors
from skimage.measure import ransac
from skimage.transform import ProjectiveTransform, warp
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

def load(name):
    a = np.asarray(Image.open(os.path.join(PROJ, "sample", name)), np.float32)/255.
    return a[..., 0]                       # canal rouge (meilleur contraste, cf etape 1)

A = load("DSC03721.JPG")
print("reference DSC03721 :", A.shape)

def register(name, K=6):
    B = load(name)
    a, b = A[::K, ::K], B[::K, ::K]
    ex = ORB(n_keypoints=4000, fast_threshold=0.02)
    ex.detect_and_extract(a); ka, da = ex.keypoints.copy(), ex.descriptors.copy()
    ex.detect_and_extract(b); kb, db = ex.keypoints.copy(), ex.descriptors.copy()
    m = match_descriptors(da, db, cross_check=True, max_ratio=0.85)
    src = kb[m[:, 1]][:, ::-1]*K           # (x,y) dans B
    dst = ka[m[:, 0]][:, ::-1]*K           # (x,y) dans A
    model, inl = ransac((src, dst), ProjectiveTransform, min_samples=4,
                        residual_threshold=6, max_trials=4000)
    err = np.linalg.norm(model(src[inl])-dst[inl], axis=1)
    print(f"{name} : {len(m)} appariements, {inl.sum()} inliers, "
          f"erreur mediane {np.median(err):.1f} px")
    return B, model, inl.sum(), float(np.median(err))

RAYONS = {"R3": -95.0, "R4": -80.0, "R5": -65.0, "R6": -50.0}
R0, R1, HW = 200.0, 2500.0, 45

def strip_from(img, tf, ang):
    """ruban le long du rayon defini dans le repere de DSC03721 ;
    tf=None -> image de reference"""
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(R0, R1, 0.5); off = np.arange(-HW, HW+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    if tf is not None:                      # coords de A -> coords de l'autre photo
        P = np.stack([X.ravel(), Y.ravel()], 1)
        Q = tf.inverse(P)
        X, Y = Q[:, 0].reshape(X.shape), Q[:, 1].reshape(Y.shape)
    return r, map_coordinates(img, [Y, X], order=1, mode="nearest")

def hp(v, sig=45.0):
    return v - gaussian_filter1d(v, sig/0.5)

def profile(V):
    cols = [hp(V[:, j]) for j in range(V.shape[1])]
    ref = cols[len(cols)//2]; MAX = int(45/0.5)
    acc = np.zeros(len(ref)); wt = np.zeros(len(ref))
    for c in cols:
        a_, b_ = np.nan_to_num(ref), np.nan_to_num(c)
        bb, bs = -2, 0
        for s in range(-MAX, MAX+1, 2):
            y = np.roll(b_, s)
            if a_.std() < 1e-9 or y.std() < 1e-9: continue
            rr = float(np.corrcoef(a_, y)[0, 1])
            if rr > bb: bb, bs = rr, s
        al = np.roll(c, bs); acc += al; wt += 1
    return acc/np.maximum(wt, 1)

def detect(r, p):
    x = np.nan_to_num(p)
    rms = np.sqrt(uniform_filter1d(x*x, 640)+1e-12)
    z = gaussian_filter1d(x/np.maximum(rms, rms.mean()*0.3), 3.0)
    m, _ = find_peaks(-z, prominence=0.42, distance=34)
    return r[m], z

PHOTOS = [("DSC03721.JPG", None), ("DSC03720.JPG", None), ("DSC03719.JPG", None)]
models = {"DSC03721.JPG": (A, None)}
for nm in ("DSC03720.JPG", "DSC03719.JPG"):
    B, mdl, ni, er = register(nm)
    if ni < 60 or er > 12:
        print(f"  recalage juge insuffisant pour {nm}"); continue
    models[nm] = (B, mdl)

print(f"\n{'rayon':<5}{'photo':<15}{'cernes':>8}{'larg.moy':>10}")
DATA = {}
for nom, ang in RAYONS.items():
    for nm, (img, mdl) in models.items():
        r, V = strip_from(img, mdl, ang)
        p = profile(V)
        rr, z = detect(r, p)
        DATA[(nom, nm)] = (rr, z, r)
        print(f"{nom:<5}{nm:<15}{len(rr):>8}"
              f"{np.mean(np.diff(rr)) if len(rr) > 1 else 0:>10.1f}")

print(f"\n=== ACCORD ENTRE PHOTOS, pour un MEME rayon ===")
print("(deux mesures du meme bois : elles DOIVENT se superposer)")
res = []
for nom in RAYONS:
    ph = [nm for nm in models if (nom, nm) in DATA]
    for p1, p2 in itertools.combinations(ph, 2):
        z1 = DATA[(nom, p1)][1]; z2 = DATA[(nom, p2)][1]
        n = min(len(z1), len(z2))
        rprof = float(np.corrcoef(z1[:n], z2[:n])[0, 1])
        # accord des positions detectees : % de cernes apparies a moins de 10 px
        a1, a2 = DATA[(nom, p1)][0], DATA[(nom, p2)][0]
        if len(a1) and len(a2):
            d = np.abs(a1[:, None]-a2[None, :]).min(axis=1)
            app = 100*(d < 10).mean()
        else: app = 0
        res.append((nom, p1[3:8], p2[3:8], rprof, app))
        print(f"  {nom}  {p1[3:8]} vs {p2[3:8]} : "
              f"correlation des profils {rprof:+.2f}   "
              f"cernes apparies a <10 px : {app:.0f} %")
rr_ = [x[3] for x in res]
print(f"\n  correlation mediane entre photos : {np.median(rr_):.2f}")
print(f"  -> si > 0.7 : mes detections sont reelles, le probleme est ailleurs")
print(f"  -> si < 0.4 : je detecte du bruit propre a chaque image")

fig, axes = plt.subplots(len(RAYONS), 1, figsize=(18, 2.6*len(RAYONS)), sharex=True)
for ax, nom in zip(axes, RAYONS):
    for nm in models:
        if (nom, nm) not in DATA: continue
        rr, z, r = DATA[(nom, nm)]
        ax.plot(r, z, lw=.9, label=nm[3:8])
    ax.set_ylabel(nom); ax.grid(alpha=.3); ax.legend(fontsize=7, ncol=3)
axes[-1].set_xlabel("rayon (px, repere de DSC03721)")
axes[0].set_title("Meme rayon physique mesure sur trois photos differentes",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "deux_photos.png"), dpi=100)
print("-> diagnostic/deux_photos.png")
