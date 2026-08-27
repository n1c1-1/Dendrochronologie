"""Test d'hypothese : la batisse a une partie XVIIe et une partie XII-XIIIe.

L'hypothese vient d'une source INDEPENDANTE (connaissance du bati), donc
restreindre la recherche a ces fenetres est legitime et augmente la puissance.
Deux controles indispensables :
 1. ou des series ALEATOIRES placent-elles leurs meilleurs pics ? (le
    referentiel est plus dense vers 1150-1250, ce qui pourrait tout expliquer)
 2. quel t faut-il atteindre DANS une fenetre restreinte pour etre credible ?
"""
import os, json, glob, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(2026)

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
NY = Y1-Y0+1; YEARS = np.arange(Y0, Y1+1)

def bp(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))
M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = bp(s["vals"]); M[a:a+len(b), j] = b
DEPTH = np.isfinite(M).sum(axis=1)
with np.errstate(invalid="ignore"):
    MASTER = np.nanmean(M, axis=1)
MASTER[DEPTH < 3] = np.nan

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 25: return np.nan
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def slide(w):
    x = bp(w); ts = np.full(NY, np.nan)
    for o in range(NY-len(x)+1):
        seg = MASTER[o:o+len(x)]
        if np.isfinite(seg).sum() < 0.9*len(x): continue
        ts[o] = tval(x, seg)
    return ts, len(x)

# fenetres donnees par le bati (annee du DERNIER cerne)
FEN = {"XII-XIIIe (1150-1300)": (1150, 1300),
       "XVIIe (1580-1700)":     (1580, 1700)}

# ---------- CONTROLE 1 : ou les series ALEATOIRES placent-elles leur pic ? ----------
print("CONTROLE 1 — 400 series aleatoires de 28 cernes : ou tombe leur meilleur pic ?")
hits = {k: 0 for k in FEN}; tot = 0; allfin = []
SIMMAX = {k: [] for k in FEN}; SIMGLOB = []
for _ in range(400):
    w = np.exp(rng.normal(0, .45, 28))*100
    ts, n = slide(w)
    if np.all(np.isnan(ts)): continue
    tot += 1
    fin = YEARS[:len(ts)]+n-1
    b = int(np.nanargmax(ts)); allfin.append(fin[b])
    SIMGLOB.append(float(ts[b]))
    for k, (a, z) in FEN.items():
        m = (fin >= a) & (fin <= z)
        if m.any():
            SIMMAX[k].append(float(np.nanmax(np.where(m, ts, np.nan))))
        if a <= fin[b] <= z: hits[k] += 1
allfin = np.array(allfin)
span = Y1-Y0
for k, (a, z) in FEN.items():
    att = 100*(z-a)/span
    print(f"  fenetre {k:<24} : {100*hits[k]/tot:>5.1f} % des pics "
          f"(attendu si uniforme : {att:.1f} %)")
print(f"  -> le referentiel ne biaise {'PAS' if abs(100*hits['XII-XIIIe (1150-1300)']/tot - 100*(1300-1150)/span) < 6 else 'OUI'} "
      f"fortement vers le XII-XIIIe")

# ---------- CONTROLE 2 : seuil de credibilite DANS chaque fenetre ----------
print(f"\nCONTROLE 2 — t maximal atteint par le hasard DANS chaque fenetre")
SEUIL = {}
for k in FEN:
    v = np.array(SIMMAX[k])
    SEUIL[k] = (float(np.median(v)), float(np.percentile(v, 95)),
                float(np.percentile(v, 99)))
    print(f"  {k:<24} : median {SEUIL[k][0]:.2f} | 95e {SEUIL[k][1]:.2f} "
          f"| 99e {SEUIL[k][2]:.2f}")
print(f"  (recherche libre sur 881 ans : median {np.median(SIMGLOB):.2f}, "
      f"95e {np.percentile(SIMGLOB,95):.2f})")

# ---------- mes series ----------
D = json.load(open(os.path.join(WORK, "serie_4mm.json")))
print(f"\n{'='*76}\nMES SERIES, RECHERCHE RESTREINTE AUX DEUX FENETRES\n{'='*76}")
print(f"{'rayon':>7}{'n':>4}  {'fenetre':<24}{'meilleur t':>11}{'annee':>7}"
      f"{'95e hasard':>12}{'  verdict'}")
OUT = []
for ang, v in sorted(D["series"].items(), key=lambda kv: int(kv[0])):
    v = np.array(v); w = np.diff(v)
    if len(w) < 25: continue
    ts, n = slide(w)
    if np.all(np.isnan(ts)): continue
    fin = YEARS[:len(ts)]+n-1
    for k, (a, z) in FEN.items():
        m = (fin >= a) & (fin <= z)
        if not m.any() or np.all(np.isnan(np.where(m, ts, np.nan))): continue
        sub = np.where(m, ts, np.nan)
        b = int(np.nanargmax(sub)); tb = float(sub[b])
        s95 = SEUIL[k][1]
        verd = "AU-DESSUS du hasard" if tb > s95 else "sous le hasard"
        print(f"{ang:>7}{n:>4}  {k:<24}{tb:>11.2f}{fin[b]:>7}{s95:>12.2f}   {verd}")
        OUT.append({"rayon": ang, "fenetre": k, "t": tb, "annee": int(fin[b]),
                    "seuil95": s95})

# ---------- accords entre rayons dans chaque fenetre ----------
print(f"\nACCORDS ENTRE RAYONS (annee du dernier cerne, par fenetre)")
for k in FEN:
    yrs = [o["annee"] for o in OUT if o["fenetre"] == k]
    ts_ = [o["t"] for o in OUT if o["fenetre"] == k]
    if yrs:
        print(f"  {k:<24} : {sorted(yrs)}  (etendue {max(yrs)-min(yrs)} ans, "
              f"t max {max(ts_):.2f})")
json.dump({"seuils": SEUIL, "resultats": OUT},
          open(os.path.join(WORK, "test_hypothese.json"), "w"), indent=1)
print("\n-> travail3/test_hypothese.json")
