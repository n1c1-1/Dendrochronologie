"""Redressement par CISAILLEMENT VARIABLE.

Dans un ruban radial (x = rayon, y = travers), un cerne devrait etre une
colonne verticale. Il est en fait incline d'un angle alpha(x) qui varie
avec le rayon. Un decalage global par colonne (ce que je faisais) ne peut
pas corriger cela : il faut un cisaillement dependant du rayon.

alpha(x) est estime par le tenseur de structure apres passe-haut selon x
(ce qui elimine deja les rayons ligneux et les stries de scie, qui sont
constants selon x).

Validation objective : la correlation inter-rayons, qui doit passer de
~0.05 a >0.5 si le redressement est correct.
"""
import os, json, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

RAYONS = {"R1": (-115., 200, 3020), "R2": (-105., 200, 2510),
          "R3": ( -95., 200, 2620), "R4": ( -80., 200, 2870),
          "R5": ( -65., 200, 3270), "R6": ( -50., 200, 3320)}
HW = 110

def get_strip(ang, r0, r1, hw=HW):
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    r = np.arange(r0, r1, 1.0); off = np.arange(-hw, hw+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="nearest")
    return r, V                                    # (nx, ny)

def highpass_x(V, sig=22.0):
    return V - gaussian_filter1d(V, sig, axis=0)

def tilt_profile(Vh, smooth=140.0):
    """angle des bandes par rapport a la verticale, en fonction du rayon."""
    A = gaussian_filter(Vh, 2.0)
    Ix = gaussian_filter(A, 1.0, order=(1, 0))     # derivee selon x (rayon)
    Iy = gaussian_filter(A, 1.0, order=(0, 1))     # derivee selon y (travers)
    w = 26.0
    Jxx = gaussian_filter(Ix*Ix, w); Jyy = gaussian_filter(Iy*Iy, w)
    Jxy = gaussian_filter(Ix*Iy, w)
    # orientation dominante du GRADIENT ; pour un cerne le gradient est ~selon x
    num = 2*Jxy; den = Jxx - Jyy
    coh = np.hypot(num, den)/np.maximum(Jxx+Jyy, 1e-12)
    ang2 = 0.5*np.arctan2(num, den)                # angle du gradient / axe x
    # moyenne circulaire ponderee sur y, pour chaque rayon
    wgt = coh*(Jxx+Jyy)
    c = (wgt*np.cos(2*ang2)).sum(axis=1); s = (wgt*np.sin(2*ang2)).sum(axis=1)
    a = 0.5*np.arctan2(s, c)                       # angle moyen du gradient
    a = gaussian_filter1d(a, smooth, mode="nearest")
    return a, coh

def shear_correct(V, alpha):
    """redresse : newV[x,y] = V[x + y*tan(alpha(x)), y]"""
    nx, ny = V.shape
    y = np.arange(ny) - ny//2
    ta = np.tan(np.clip(alpha, -0.9, 0.9))
    XX = np.arange(nx)[:, None] + y[None, :]*ta[:, None]
    YY = np.broadcast_to(np.arange(ny)[None, :], (nx, ny))
    return map_coordinates(V, [XX, YY], order=1, mode="nearest")

def bp_index(v, w=5):
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm, 1e-3, None))

def detect(prof, r, prom=0.42):
    x = np.nan_to_num(prof)
    from scipy.ndimage import uniform_filter1d
    rms = np.sqrt(uniform_filter1d(x*x, 320) + 1e-12)
    z = x/np.maximum(rms, rms.mean()*0.3)
    z = gaussian_filter1d(z, 3.0)
    m, _ = find_peaks(-z, prominence=prom, distance=16)
    return r[m], z

out = {}
print(f"{'rayon':<6}{'inclinaison (deg)':>20}{'cernes avant':>14}{'cernes apres':>14}"
      f"{'contraste':>11}")
fig, axes = plt.subplots(len(RAYONS), 1, figsize=(18, 2.4*len(RAYONS)), sharex=True)
for ax, (nom, (ang, r0, r1)) in zip(axes, RAYONS.items()):
    r, V = get_strip(ang, r0, r1)
    Vh = highpass_x(V)
    alpha, coh = tilt_profile(Vh)
    Vs = shear_correct(Vh, alpha)
    # marge : on jette les bords ou le cisaillement extrapole
    mrg = int(np.abs(np.tan(alpha)).max()*HW) + 5
    prof_av = Vh.mean(axis=1)
    prof_ap = Vs[:, 20:-20].mean(axis=1)
    ra, za = detect(prof_av, r)
    rb, zb = detect(prof_ap, r)
    out[nom] = {"angle": ang, "r0": r0, "r1": r1,
                "r_ring": rb.tolist(), "widths": np.diff(rb).tolist(),
                "alpha_deg": np.degrees(alpha).tolist()}
    ad = np.degrees(alpha)
    print(f"{nom:<6}{ad.min():>9.1f} a {ad.max():<8.1f}{len(ra):>14}{len(rb):>14}"
          f"{prof_ap.std()/max(prof_av.std(),1e-9):>10.2f}x")
    ax.plot(r, zb, lw=.9, color="#333")
    ax.plot(rb, zb[np.searchsorted(r, rb)], "v", color="#c1443c", ms=4)
    ax2 = ax.twinx(); ax2.plot(r, ad, lw=1, color="#3b6ea5", alpha=.6)
    ax2.set_ylabel("incl.", color="#3b6ea5", fontsize=8)
    ax.set_ylabel(f"{nom}\n{ang:.0f}"); ax.grid(alpha=.3)
axes[-1].set_xlabel("rayon (px)")
axes[0].set_title("Apres cisaillement variable — profils et inclinaison estimee (bleu)",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "cisaillement.png"), dpi=95)

# ---------- validation : correlation inter-rayons avec decalage ----------
names = list(out); B = {k: bp_index(out[k]["widths"]) for k in names}
print(f"\n=== validation : correlation inter-rayons (decalage libre +/-20) ===")
rs = []
for a, b in itertools.combinations(names, 2):
    x, y = B[a], B[b]; best = -2; bl = 0
    for lag in range(-20, 21):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < 28: continue
        if xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        c = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
        if c > best: best, bl = c, lag
    rs.append(best)
    print(f"  {a}-{b}: r={best:+.2f} (lag {bl:+d})")
print(f"\n  MEDIANE {np.median(rs):.2f}   (avant cisaillement : 0.36 ; "
      f"hasard : 0.40 ; objectif : > 0.55)")
json.dump(out, open(os.path.join(WORK, "series_shear.json"), "w"), indent=1)
print("-> diagnostic/cisaillement.png")
