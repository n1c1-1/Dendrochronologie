"""Dernier recours technique : analyse spectrale + demodulation de phase.

1) Le profil radial contient-il seulement une periodicite de cerne ?
   (pic spectral net vers 1/45 px, coherent entre rayons ?)
2) Si oui : extraire les cernes par la PHASE du signal analytique plutot
   que par des pics isoles. La phase utilise tout le signal et donne une
   sequence monotone et reguliere par construction.
"""
import os, json, pickle, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.signal import hilbert, get_window

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
DATA = pickle.load(open(os.path.join(WORK, "profils_3photos.pkl"), "rb"))
STEP = 0.5
print("rayons disponibles :", list(DATA))

# ---------- 1. spectre ----------
print(f"\n=== SPECTRE : y a-t-il une periodicite de cerne ? ===")
print(f"{'rayon':<6}{'periode dominante':>20}{'puissance relative':>21}{'largeur du pic':>17}")
fig, ax = plt.subplots(2, 1, figsize=(16, 9))
periods, spectra = None, {}
for nom, (r, P) in DATA.items():
    z = P.mean(axis=0)
    z = z - gaussian_filter1d(z, 200/STEP)
    w = get_window("hann", len(z))
    F = np.abs(np.fft.rfft(z*w))**2
    fr = np.fft.rfftfreq(len(z), STEP)
    band = (fr > 1/200) & (fr < 1/18)      # periodes de 18 a 200 px
    fb, Fb = fr[band], F[band]
    Fb = Fb/Fb.sum()
    k = int(np.argmax(Fb)); per = 1/fb[k]
    # puissance dans +/-20 % autour du pic
    near = (fb > fb[k]*0.8) & (fb < fb[k]*1.25)
    rel = Fb[near].sum()
    # largeur a mi-hauteur en periodes
    half = Fb >= Fb[k]/2
    idx = np.flatnonzero(half)
    lo, hi = 1/fb[idx.max()], 1/fb[idx.min()]
    spectra[nom] = (fb, Fb)
    print(f"{nom:<6}{per:>17.0f} px{100*rel:>19.0f} %{f'{lo:.0f}-{hi:.0f} px':>17}")
    ax[0].plot(1/fb, Fb, lw=1, label=f"{nom} ({per:.0f} px)")
ax[0].set_xlim(18, 200); ax[0].set_xlabel("periode (px)")
ax[0].set_ylabel("puissance normalisee"); ax[0].legend(fontsize=8, ncol=4)
ax[0].set_title("Spectre des profils radiaux — un vrai signal de cernes donnerait "
                "un pic net et au MEME endroit pour tous les rayons", fontweight="bold")
ax[0].grid(alpha=.3)

# reference : spectre d'un bruit
rng = np.random.default_rng(5)
ref = []
for _ in range(200):
    z = gaussian_filter1d(rng.normal(0, 1, len(DATA["A"][0])), 8/STEP)
    w = get_window("hann", len(z))
    F = np.abs(np.fft.rfft(z*w))**2
    fr = np.fft.rfftfreq(len(z), STEP); band = (fr > 1/200) & (fr < 1/18)
    Fb = F[band]/F[band].sum()
    k = int(np.argmax(Fb))
    near = (fr[band] > fr[band][k]*0.8) & (fr[band] < fr[band][k]*1.25)
    ref.append(Fb[near].sum())
print(f"\n  bruit lisse de reference : puissance relative au pic "
      f"{100*np.median(ref):.0f} % (median), {100*np.percentile(ref,90):.0f} % (90e c.)")

# ---------- 2. demodulation de phase ----------
print(f"\n=== DEMODULATION DE PHASE ===")
def demod(r, z, per0):
    zz = z - gaussian_filter1d(z, 3*per0/STEP)
    zz = gaussian_filter1d(zz, 0.25*per0/STEP)      # garde la bande du cerne
    a = hilbert(zz)
    ph = np.unwrap(np.angle(a))
    ph = ph - ph[0]
    # la phase doit croitre de 2pi par cerne ; on impose la monotonie
    ph = np.maximum.accumulate(ph)
    n = int(ph[-1]//(2*np.pi))
    if n < 5: return np.array([]), ph
    tgt = np.arange(1, n+1)*2*np.pi
    pos = np.interp(tgt, ph, r)
    return pos, ph

def bpi(v, w=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

SER = {}
print(f"{'rayon':<6}{'periode':>9}{'cernes':>8}{'larg.moy':>10}{'cv':>7}")
for nom, (r, P) in DATA.items():
    z = P.mean(axis=0)
    rms = np.sqrt(uniform_filter1d(z*z, int(320/STEP))+1e-12)
    z = z/np.maximum(rms, rms.mean()*0.3)
    fb, Fb = spectra[nom]; per = 1/fb[int(np.argmax(Fb))]
    pos, ph = demod(r, z, per)
    if len(pos) < 5: continue
    w = np.diff(pos)
    SER[nom] = pos
    print(f"{nom:<6}{per:>9.0f}{len(pos):>8}{w.mean():>10.1f}{w.std()/w.mean():>7.2f}")
    ax[1].plot(r, ph/(2*np.pi), lw=1, label=nom)
ax[1].set_xlabel("rayon (px)"); ax[1].set_ylabel("phase / 2pi = n° de cerne")
ax[1].legend(fontsize=8, ncol=4); ax[1].grid(alpha=.3)
ax[1].set_title("Phase demodulee : la pente donne directement le n° de cerne")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "spectre_demod.png"), dpi=100)

rs = []
for a, b in itertools.combinations(SER, 2):
    x, y = bpi(np.diff(SER[a])), bpi(np.diff(SER[b]))
    best = -2
    for lag in range(-20, 21):
        xi, yi = (x, y[lag:]) if lag >= 0 else (x[-lag:], y)
        n = min(len(xi), len(yi))
        if n < 25 or xi[:n].std() < 1e-9 or yi[:n].std() < 1e-9: continue
        best = max(best, float(np.corrcoef(xi[:n], yi[:n])[0, 1]))
    if best > -2: rs.append(best)
print(f"\n  correlation inter-rayons apres demodulation : "
      f"mediane {np.median(rs):.2f}  (hasard 0.40 ; objectif > 0.55)")
json.dump({k: v.tolist() for k, v in SER.items()},
          open(os.path.join(WORK, "series_demod.json"), "w"))
print("-> diagnostic/spectre_demod.png")
