"""Etape 10 : mesure finale des series de cernes sur 6 rayons."""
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

# angle -> (rayon interieur, rayon exterieur du bois mesurable)
RAYONS = {
    "R1": (-115.0, 170, 3040),
    "R2": (-105.0, 170, 2530),
    "R3": ( -95.0, 170, 2640),
    "R4": ( -80.0, 170, 2890),
    "R5": ( -65.0, 170, 3290),
    "R6": ( -50.0, 170, 3340),
}
HW, RSTEP = 45, 0.5

def strip(a, r0, r1):
    t = np.radians(a); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, RSTEP); off = np.arange(-HW, HW+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=np.nan)
    V[(X < 1) | (X >= G.shape[1]-1) | (Y < 1) | (Y >= G.shape[0]-1)] = np.nan
    return r, V

def hp(v, sig_px=45.0):
    m = np.isfinite(v) & (v > 0.13)
    if m.sum() < 200: return None
    i = np.arange(len(v))
    f = np.interp(i, i[m], v[m])
    d = f - gaussian_filter1d(f, sig_px/RSTEP)
    d[~m] = np.nan
    return d

def stack(V):
    """recale les colonnes (les cernes sont obliques au ruban) puis moyenne"""
    cols = [hp(V[:, j]) for j in range(V.shape[1])]
    mid = V.shape[1]//2
    ref = cols[mid]
    if ref is None: return None, 0.0
    MAX = int(45/RSTEP); shifts = []
    acc = np.zeros(len(ref)); wt = np.zeros(len(ref))
    for c in cols:
        if c is None: continue
        a = np.nan_to_num(ref); b = np.nan_to_num(c)
        bb, bs = -2.0, 0
        for s in range(-MAX, MAX+1, 2):
            y = np.roll(b, s)
            m = np.isfinite(ref) & np.isfinite(np.roll(c, s))
            if m.sum() < 600: continue
            if a[m].std() < 1e-8 or y[m].std() < 1e-8: continue
            r = float(np.corrcoef(a[m], y[m])[0, 1])
            if r > bb: bb, bs = r, s
        shifts.append(bs*RSTEP)
        al = np.roll(c, bs); m = np.isfinite(al)
        acc[m] += al[m]; wt[m] += 1
    prof = np.where(wt > V.shape[1]*0.35, acc/np.maximum(wt, 1), np.nan)
    return prof, float(np.std(shifts))

def norm_local(d, win_px=350.0):
    x = np.nan_to_num(d)
    rms = np.sqrt(uniform_filter1d(x*x, int(win_px/RSTEP)) + 1e-12)
    fl = rms[np.isfinite(d)].mean()*0.3
    return np.where(np.isfinite(d), d/np.maximum(rms, fl), np.nan)

series = {}
print(f"{'rayon':<6}{'angle':>7}{'r_ext':>7}{'cernes':>8}{'larg.moy':>10}"
      f"{'disp.':>7}{'contr.':>8}")
fig, axes = plt.subplots(len(RAYONS), 1, figsize=(19, 2.6*len(RAYONS)), sharex=True)
for ax, (nom, (ang, r0, r1)) in zip(axes, RAYONS.items()):
    r, V = strip(ang, r0, r1)
    prof, disp = stack(V)
    if prof is None: continue
    p = norm_local(prof)
    ok = np.isfinite(p)
    ps = np.full_like(p, np.nan)
    ps[ok] = gaussian_filter1d(p[ok], 3.0)
    mins, _ = find_peaks(-np.nan_to_num(ps), prominence=0.40, distance=int(17/RSTEP))
    mins = mins[np.isfinite(ps[mins])]
    rr = r[mins]
    w = np.diff(rr)
    series[nom] = {"angle": ang, "r_ring": rr.tolist(), "widths": w.tolist(),
                   "r0": r0, "r1": r1, "disp": disp}
    print(f"{nom:<6}{ang:>7.0f}{r1:>7}{len(rr):>8}{(w.mean() if len(w) else 0):>10.1f}"
          f"{disp:>7.1f}{np.nanstd(ps):>8.2f}")
    ax.plot(r, ps, lw=.9, color="#333")
    ax.plot(rr, ps[mins], "v", color="#c1443c", ms=4)
    ax.set_ylabel(f"{nom}\n{ang:.0f} deg"); ax.grid(alpha=.3); ax.set_xlim(150, 3400)
axes[-1].set_xlabel("rayon depuis la moelle (px)")
axes[0].set_title("Mesure finale : profils normalises et limites de cernes detectees",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "mesure_finale.png"), dpi=95)

n = [len(series[k]["r_ring"]) for k in series]
print(f"\nnombre de cernes : {n}  -> mediane {int(np.median(n))}, "
      f"ecart {min(n)}-{max(n)}")
json.dump(series, open(os.path.join(WORK, "series.json"), "w"), indent=1)
print("-> travail/series.json  |  diagnostic/mesure_finale.png")
