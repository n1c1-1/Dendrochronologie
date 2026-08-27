"""Balayage systematique de MES hypotheses de methode.

On teste, en croisant :
  - le SENS de la serie (moelle->ecorce ou l'inverse)
  - l'indexation (Baillie-Pilcher 5 ans, spline, log simple, rapport)
  - le recouvrement minimal
Chaque combinaison est d'abord VALIDEE sur des series de date connue.
Ce qui marche sur les series connues sera applique a la poutre.
"""
import os, json, glob, re, itertools
import numpy as np
from scipy.ndimage import gaussian_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(5)

def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p)}
        for k in ("ESP", "LON", "ORI"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m: rec[k] = m.group(1)
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        out.append(rec)
    return out
S = []
for f in sorted(glob.glob(os.path.join(D46, "*.txt"))): S += parse(f)
S = [s for s in S if s.get("vals") and s.get("ESP") == "QU" and s.get("ORI")
     and len(s["vals"]) == int(s.get("LON", -1)) and min(s["vals"]) > 0]
Y0 = min(int(s["ORI"]) for s in S); Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1
FILES = np.array([s["file"] for s in S])

# ---------------- indexations ----------------
def idx_bp(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

def idx_spline(v, sig=15.0):
    v = np.asarray(v, float); lv = np.log(np.clip(v, 1e-3, None))
    return lv - gaussian_filter1d(lv, sig, mode="nearest")

def idx_ratio(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return v/np.clip(mm, 1e-6, None)

def idx_diflog(v):
    v = np.asarray(v, float); lv = np.log(np.clip(v, 1e-3, None))
    d = np.diff(lv); return np.concatenate([[0.0], d])

IDXF = {"BP5": idx_bp, "spline15": idx_spline, "ratio5": idx_ratio,
        "diflog": idx_diflog}

def matrice(fn):
    Mx = np.full((NY, len(S)), np.nan)
    for j, s in enumerate(S):
        a = int(s["ORI"])-Y0; b = fn(s["vals"]); Mx[a:a+len(b), j] = b
    return Mx

MATS = {k: matrice(f) for k, f in IDXF.items()}

def consensus(x, Mx, cols, minov, tseuil=3.5):
    n = len(x); nb = np.zeros(NY)
    for o in range(NY-n+1):
        seg = Mx[o:o+n, cols]
        m = np.isfinite(seg); ov = m.sum(axis=0)
        good = np.flatnonzero(ov >= minov)
        if not len(good): continue
        c = 0
        for jj in good:
            mm = m[:, jj]; a_ = x[mm]; b_ = seg[mm, jj]
            if a_.std() < 1e-9 or b_.std() < 1e-9: continue
            r = np.clip(np.corrcoef(a_, b_)[0, 1], -.999999, .999999)
            nn = int(mm.sum()); t = r*np.sqrt(nn-2)/np.sqrt(1-r*r)
            if t >= tseuil: c += 1
        nb[o] = c
    return nb

# ---------------- validation par combinaison ----------------
N = 71
ECH = S[::6]
print(f"validation sur {len([s for s in ECH if len(s['vals'])>=N])} series connues, "
      f"N={N}\n")
print(f"{'indexation':<12}{'sens':<10}{'minov':>7}{'reussite':>10}")
best = None
for nom, fn in IDXF.items():
    Mx = MATS[nom]
    for sens in ("normal", "inverse"):
        for minov in (45, 60):
            ok = tot = 0
            for s in ECH:
                v = np.asarray(s["vals"], float)
                if len(v) < N: continue
                sub = v[-N:]; vrai = int(s["ORI"])+len(v)-N
                w = sub[::-1] if sens == "inverse" else sub
                cols = np.flatnonzero(FILES != s["file"])
                nb = consensus(fn(w), Mx, cols, minov)
                tot += 1
                if Y0+int(np.argmax(nb)) == vrai: ok += 1
            p = 100*ok/max(tot, 1)
            print(f"{nom:<12}{sens:<10}{minov:>7}{p:>9.0f}%")
            if best is None or p > best[0]:
                best = (p, nom, sens, minov)
print(f"\nMEILLEURE COMBINAISON : {best[1]}, sens {best[2]}, "
      f"recouvrement {best[3]}  ->  {best[0]:.0f} %")
json.dump({"pct": best[0], "index": best[1], "sens": best[2], "minov": best[3]},
          open(os.path.join(WORK, "methode.json"), "w"), indent=1)
