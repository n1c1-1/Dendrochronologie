"""Etape 6 : mesure le long de rayons etroits (methode du dendrochronologue).

Pour chaque rayon : ruban etroit, recalage interne des colonnes, profil
moyen, normalisation d'amplitude locale (pour que les cernes externes fins
pesent autant que les internes larges), puis detection des limites.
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
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

RAYONS = {"A_-80": -80.0, "B_-65": -65.0, "C_-50": -50.0,
          "D_-38": -38.0, "E_-26": -26.0}
HW    = 45            # demi-largeur du ruban (px)
RSTEP = 0.5
RMAX  = 3200.0

def strip(ang_deg):
    t = np.radians(ang_deg)
    u = np.array([np.cos(t), np.sin(t)])
    n = np.array([-u[1], u[0]])
    r = np.arange(60.0, RMAX, RSTEP)
    off = np.arange(-HW, HW+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
    V[(X < 1) | (X >= G.shape[1]-1) | (Y < 1) | (Y >= G.shape[0]-1)] = np.nan
    return r, V

def hp(v, sig=55):
    m = np.isfinite(v) & (v > 0.15)
    if m.sum() < 200: return None
    idx = np.arange(len(v))
    f = np.interp(idx, idx[m], v[m])
    d = f - gaussian_filter1d(f, sig/RSTEP*0.5)
    d[~m] = np.nan
    return d

def align_and_stack(V):
    """recale les colonnes du ruban entre elles avant de moyenner"""
    ncol = V.shape[1]; mid = ncol//2
    cols = [hp(V[:, j]) for j in range(ncol)]
    ref = cols[mid]
    if ref is None: return None, 0.0
    acc = np.zeros_like(ref); wgt = np.zeros_like(ref); shifts = []
    MAX = int(40/RSTEP)
    for j, c in enumerate(cols):
        if c is None: continue
        a = np.nan_to_num(ref); b = np.nan_to_num(c)
        best, bs = -2.0, 0
        for s in range(-MAX, MAX+1, 2):
            bb = np.roll(b, s)
            m = np.isfinite(ref) & np.isfinite(np.roll(c, s))
            if m.sum() < 800: continue
            x, y = a[m], bb[m]
            if x.std() < 1e-7 or y.std() < 1e-7: continue
            r = float(np.corrcoef(x, y)[0, 1])
            if r > best: best, bs = r, s
        shifts.append(bs)
        al = np.roll(c, bs)
        m = np.isfinite(al)
        acc[m] += al[m]; wgt[m] += 1
    out = np.where(wgt > ncol*0.3, acc/np.maximum(wgt, 1), np.nan)
    return out, float(np.std(shifts))

def normalize_local(d, win=400):
    """egalise l'amplitude : les cernes fins externes comptent autant"""
    m = np.isfinite(d)
    x = np.nan_to_num(d)
    rms = np.sqrt(uniform_filter1d(x**2, int(win/RSTEP)) + 1e-12)
    out = np.where(m, d/np.maximum(rms, rms[m].mean()*0.25), np.nan)
    return out

res = {}
print(f"{'rayon':<8}{'r_max':>8}{'cernes':>8}{'larg.med':>10}{'disp.recal':>12}{'contraste':>11}")
fig, axes = plt.subplots(len(RAYONS), 1, figsize=(18, 3.0*len(RAYONS)), sharex=True)
for ax, (nom, ang) in zip(axes, RAYONS.items()):
    r, V = strip(ang)
    prof, sh = align_and_stack(V)
    if prof is None: continue
    # limite exterieure du bois sur ce rayon
    val = np.isfinite(V).all(axis=1) & (np.nanmean(V, axis=1) > 0.17)
    k = len(r)-1
    while k > 400 and not val[k-int(80/RSTEP):k].all(): k -= 1
    rlim = r[k]
    keep = (r > 190) & (r < rlim-25)
    p = np.where(keep, normalize_local(prof), np.nan)
    ps = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    ps[ok] = gaussian_filter1d(p[ok], 2.0/RSTEP*0.7)
    mins, _ = find_peaks(-np.nan_to_num(ps), prominence=0.45, distance=int(18/RSTEP))
    mins = mins[np.isfinite(ps[mins])]
    rr = r[mins]
    w = np.diff(rr) if len(rr) > 1 else np.array([0])
    res[nom] = {"ang": ang, "r": rr.tolist(), "rlim": float(rlim)}
    print(f"{nom:<8}{rlim:>8.0f}{len(rr):>8}{np.median(w):>10.0f}{sh*RSTEP:>12.1f}"
          f"{np.nanstd(ps):>11.2f}")
    ax.plot(r, ps, lw=.9, color="#333")
    ax.plot(rr, ps[mins], "v", color="#c1443c", ms=4)
    ax.axvline(rlim, color="g", ls="--", lw=1)
    ax.set_ylabel(nom); ax.grid(alpha=.3); ax.set_xlim(0, RMAX)
axes[-1].set_xlabel("rayon depuis la moelle (px)")
axes[0].set_title("Profils normalises par rayon — creux rouges = limites de cernes",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "rayons_profils.png"), dpi=100)
json.dump(res, open(os.path.join(WORK, "rayons.json"), "w"), indent=1)
print("-> diagnostic/rayons_profils.png")
