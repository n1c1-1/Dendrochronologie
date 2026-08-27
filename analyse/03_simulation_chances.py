"""Analyse approfondie des chances de datation contre le corpus 46DENDRO."""
import os, glob, re, json
import numpy as np

D = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
OUT = os.path.dirname(D)
rng = np.random.default_rng(7)

def parse(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"name": b.splitlines()[0].strip(), "file": os.path.basename(path)}
        for k in ("ESP", "LON", "ORI", "TER", "AUB"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m: rec[k] = m.group(1)
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        out.append(rec)
    return out

S = []
for f in sorted(glob.glob(os.path.join(D, "*.txt"))): S += parse(f)
S = [s for s in S if s.get("vals") and s.get("ESP") == "QU" and s.get("ORI")
     and len(s["vals"]) == int(s.get("LON", -1)) and min(s["vals"]) > 0]
for s in S: s["ori"] = int(s["ORI"]); s["v"] = np.array(s["vals"], float)

Y0 = min(s["ori"] for s in S); Y1 = max(s["ori"]+len(s["v"])-1 for s in S)
YEARS = np.arange(Y0, Y1+1); NY = len(YEARS)
FILES = sorted(set(s["file"] for s in S))

def bp_index(v, w=5):
    n = len(v)
    if n < w+2: return None
    mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm, 1e-3, None))

for s in S: s["bp"] = bp_index(s["v"])
S = [s for s in S if s["bp"] is not None]
M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = s["ori"]-Y0; M[a:a+len(s["bp"]), j] = s["bp"]

DEPTH = np.isfinite(M).sum(axis=1)
MINDEPTH = 3

# masters "leave-one-building-out" precalcules
MASTERS = {}
for f in FILES:
    keep = [k for k, o in enumerate(S) if o["file"] != f]
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = np.nanmean(M[:, keep], axis=1)
    d = np.isfinite(M[:, keep]).sum(axis=1)
    mu[d < MINDEPTH] = np.nan
    MASTERS[f] = mu

print("=== 1. QUALITE DU REFERENTIEL 46DENDRO ===")
print(f"series chene: {len(S)}   batiments: {len(FILES)}   couverture: {Y0}-{Y1}")
# correlation moyenne inter-series (rbar) par periode
def rbar(a, b_years):
    sel = M[b_years]
    cols = [c for c in range(sel.shape[1]) if np.isfinite(sel[:, c]).sum() >= 30]
    rs = []
    for i in range(len(cols)):
        for j in range(i+1, len(cols)):
            x, y = sel[:, cols[i]], sel[:, cols[j]]
            m = np.isfinite(x) & np.isfinite(y)
            if m.sum() >= 30: rs.append(np.corrcoef(x[m], y[m])[0, 1])
    return (np.mean(rs) if rs else np.nan), len(cols), len(rs)

print(f"\n{'periode':<12}{'profondeur moy':>15}{'rbar':>8}{'EPS(n=1)':>10}  datable ?")
PERIODES = [(1050,1150),(1150,1250),(1250,1350),(1350,1450),(1450,1550),
            (1550,1650),(1650,1750),(1750,1850),(1850,1894)]
qual = {}
for a, b in PERIODES:
    idx = np.where((YEARS>=a)&(YEARS<b))[0]
    r, nser, npair = rbar(None, idx)
    dm = DEPTH[idx].mean()
    # EPS pour une serie unique testee contre un master de profondeur dm
    eps = (dm*r)/(1+(dm-1)*r) if np.isfinite(r) and dm >= 1 else np.nan
    verdict = ("solide" if dm >= 10 and np.isfinite(r) and r > 0.3 else
               "fragile" if dm >= 3 else "AVEUGLE")
    qual[(a,b)] = (dm, r, verdict)
    print(f"{a}-{b-1:<7}{dm:>15.1f}{r:>8.2f}{eps:>10.2f}  {verdict}")

# ---------- simulation ----------
def t_bp(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = m.sum()
    if n < 30: return np.nan
    a, b = x[m], y[m]
    if a.std() < 1e-9 or b.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b)[0,1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def slide(bp, master, minov):
    n = len(bp); ts = np.full(NY, np.nan)
    for off in range(NY-n+1):
        seg = master[off:off+n]
        if np.isfinite(seg).sum() < minov: continue
        ts[off] = t_bp(bp, seg)
    return ts

def noisy(v, sigma, nradii=1, nmiss=0, nfals=0):
    """moyenne de nradii rayons bruites -> reduit le bruit en 1/sqrt(n)"""
    acc = np.zeros(len(v))
    for _ in range(nradii):
        acc += v*np.exp(rng.normal(0, sigma, len(v)))
    w = acc/nradii
    for _ in range(nmiss):
        i = rng.integers(1, len(w)-1); w[i-1] += w[i]; w = np.delete(w, i)
    for _ in range(nfals):
        i = rng.integers(1, len(w)-1); h = w[i]/2; w = np.insert(w, i, h); w[i+1] = h
    return w

SCEN = [
  ("A. mesure parfaite",              0.00, 1, 0, 0),
  ("B. photo, 1 rayon (s=12%)",       0.12, 1, 0, 0),
  ("C. photo, 3 rayons moyennes",     0.12, 3, 0, 0),
  ("D. photo 3 rayons + 1 manque",    0.12, 3, 1, 0),
  ("E. photo 3 rayons + 2 erreurs",   0.12, 3, 1, 1),
]
NS = [50, 60, 70, 90]
TMIN = 5.0

print("\n\n=== 2. TAUX DE DATATION CORRECTE (leave-one-building-out) ===")
print("critere strict : bonne annee + t>=5 + ecart >=1 avec le 2e candidat\n")
print(f"{'scenario':<30}" + "".join(f"{'N='+str(n):>8}" for n in NS))
detail = {}
for lbl, sig, nr, nm, nf in SCEN:
    row = []
    for N in NS:
        ok = tot = short = 0
        for s in S:
            v = s["v"]
            if len(v) < N: continue
            sub = v[-N:]; true_ori = s["ori"]+len(v)-N
            bp = bp_index(noisy(sub, sig, nr, nm, nf))
            if bp is None: continue
            ts = slide(bp, MASTERS[s["file"]], int(0.9*len(bp)))
            if np.all(np.isnan(ts)): continue
            tot += 1
            best = int(np.nanargmax(ts)); tb = ts[best]
            mk = np.ones(NY, bool); mk[max(0,best-5):best+6] = False
            t2 = np.nanmax(np.where(mk, ts, np.nan))
            if (Y0+best == true_ori) and tb >= TMIN and (tb-t2) >= 1.0: ok += 1
            # top-3 : la vraie date figure-t-elle parmi les 3 meilleurs pics ?
            order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1][:3]
            if any(abs(Y0+int(o)-true_ori) <= 1 for o in order): short += 1
        row.append(100.0*ok/max(tot,1))
        detail[(lbl,N)] = (ok, short, tot)
    print(f"{lbl:<30}" + "".join(f"{r:>7.0f}%" for r in row))

print("\n(pour info, scenario C : la vraie date figure dans le TOP-3 des pics)")
print(f"{'':<30}" + "".join(f"{'N='+str(n):>8}" for n in NS))
row = [100.0*detail[("C. photo, 3 rayons moyennes",n)][1]/max(detail[("C. photo, 3 rayons moyennes",n)][2],1) for n in NS]
print(f"{'  top-3':<30}" + "".join(f"{r:>7.0f}%" for r in row))

# ---------- 3. par periode, scenario C, N=65 ----------
print("\n\n=== 3. TAUX DE REUSSITE SELON L'EPOQUE (scenario C, N=65) ===")
print("(depend de la profondeur du referentiel a cette periode)\n")
N = 65
buckets = {}
for s in S:
    v = s["v"]
    if len(v) < N: continue
    sub = v[-N:]; true_ori = s["ori"]+len(v)-N; true_ter = true_ori+N-1
    bp = bp_index(noisy(sub, 0.12, 3, 0, 0))
    ts = slide(bp, MASTERS[s["file"]], int(0.9*len(bp)))
    if np.all(np.isnan(ts)): continue
    best = int(np.nanargmax(ts)); tb = ts[best]
    mk = np.ones(NY, bool); mk[max(0,best-5):best+6] = False
    t2 = np.nanmax(np.where(mk, ts, np.nan))
    hit = (Y0+best == true_ori) and tb >= TMIN and (tb-t2) >= 1.0
    for a, b in PERIODES:
        if a <= true_ter < b:
            k = buckets.setdefault((a,b), [0,0]); k[0] += hit; k[1] += 1
print(f"{'periode (fin de serie)':<26}{'n test':>8}{'reussite':>11}   referentiel")
for a, b in PERIODES:
    if (a,b) in buckets:
        ok, tot = buckets[(a,b)]
        print(f"{str(a)+'-'+str(b-1):<26}{tot:>8}{100.0*ok/tot:>10.0f}%   {qual[(a,b)][2]}")

json.dump({f"{k[0]}|{k[1]}": [int(x) for x in v] for k, v in detail.items()},
          open(os.path.join(OUT, "simul2.json"), "w"), indent=1)
print("\n-> simul2.json")
