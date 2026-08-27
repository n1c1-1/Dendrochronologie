"""Classement des candidats de datation, avec probabilite calibree."""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(17)

# ---------- referentiel ----------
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

def bp(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = bp(s["vals"]); M[a:a+len(b), j] = b
with np.errstate(invalid="ignore"):
    MASTER = np.nanmean(M, axis=1)
MASTER[np.isfinite(M).sum(axis=1) < 3] = np.nan

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 25: return np.nan
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def slide(w, master=None):
    mm = MASTER if master is None else master
    x = bp(w); ts = np.full(NY, np.nan)
    for o in range(NY-len(x)+1):
        seg = mm[o:o+len(x)]
        if np.isfinite(seg).sum() < 0.9*len(x): continue
        ts[o] = tval(x, seg)
    return ts, len(x)

# ---------- calibration pour series COURTES ----------
def master_without(fn):
    keep = [k for k, o in enumerate(S) if o["file"] != fn]
    with np.errstate(invalid="ignore"):
        mu = np.nanmean(M[:, keep], axis=1)
    mu[np.isfinite(M[:, keep]).sum(axis=1) < 3] = np.nan
    return mu

def calibrate(N, sigma=0.20, ntest=120):
    """P(bonne annee | t) pour des series de N cernes, bruit de mesure sigma"""
    rows = []
    for s in S[::3][:ntest]:
        v = np.array(s["vals"], float)
        if len(v) < N: continue
        sub = v[-N:]*np.exp(rng.normal(0, sigma, N))
        vrai = int(s["ORI"])+len(v)-N
        ts, n = slide(sub, master_without(s["file"]))
        if np.all(np.isnan(ts)): continue
        b = int(np.nanargmax(ts)); tb = float(ts[b])
        mk = np.ones(NY, bool); mk[max(0, b-5):b+6] = False
        mg = tb - float(np.nanmax(np.where(mk, ts, np.nan)))
        rows.append((tb, mg, Y0+b == vrai))
    return rows

print("calibration pour une serie de 30 cernes (bruit de mesure 20 %)...")
CAL = calibrate(30)
print(f"  {len(CAL)} essais")
BINS = [(0, 3), (3, 3.5), (3.5, 4), (4, 4.5), (4.5, 5), (5, 6), (6, 99)]
print(f"\n{'t':>12}{'n':>6}{'P(correct)':>12}")
PROB = {}
for lo, hi in BINS:
    sub = [r for r in CAL if lo <= r[0] < hi]
    if not sub: continue
    p = sum(r[2] for r in sub)/len(sub)
    PROB[(lo, hi)] = p
    print(f"{f'{lo}-{hi}':>12}{len(sub):>6}{100*p:>11.0f}%")
tt = np.array([r[0] for r in CAL])
print(f"\n  t maximal obtenu par des series de 30 cernes : "
      f"median {np.median(tt):.2f}, 90e {np.percentile(tt,90):.2f}, "
      f"95e {np.percentile(tt,95):.2f}, 99e {np.percentile(tt,99):.2f}")

def pcorr(t):
    for (lo, hi), p in PROB.items():
        if lo <= t < hi: return p
    return float("nan")

# ---------- candidats sur la poutre 2 ----------
D = json.load(open(os.path.join(WORK, "serie_4mm.json")))
print(f"\n{'='*74}\nCANDIDATS — POUTRE 2 (bois a croissance rapide, ~30 cernes/rayon)\n{'='*74}")
ALL = []
for ang, v in D["series"].items():
    v = np.array(v); w = np.diff(v)
    if len(w) < 25: continue
    ts, n = slide(w)
    if np.all(np.isnan(ts)): continue
    order = np.argsort(np.where(np.isnan(ts), -9e9, ts))[::-1]
    for o in order[:4]:
        fin = Y0+int(o)+n-1
        ALL.append({"rayon": ang, "n": n, "t": float(ts[o]),
                    "debut": Y0+int(o), "fin": fin})
ALL.sort(key=lambda d: -d["t"])
print(f"{'rang':>5}{'annee fin':>11}{'debut':>7}{'t':>7}{'rayon':>8}{'n':>5}"
      f"{'P(correcte)':>13}   ")
seen = set()
RANK = []
for d in ALL:
    if d["fin"] in seen: continue
    seen.add(d["fin"]); RANK.append(d)
    if len(RANK) > 12: break
for i, d in enumerate(RANK, 1):
    p = pcorr(d["t"])
    print(f"{i:>5}{d['fin']:>11}{d['debut']:>7}{d['t']:>7.2f}{d['rayon']:>8}"
          f"{d['n']:>5}{100*p:>12.0f}%")

# accords entre rayons
from collections import Counter
cnt = Counter()
for d in ALL:
    if d["t"] >= 3.0: cnt[d["fin"]] += 1
multi = [(y, c) for y, c in cnt.most_common() if c > 1]
print(f"\nannees proposees par PLUSIEURS rayons (t>=3) : "
      f"{multi if multi else 'aucune'}")

json.dump({"calibration_n30": {f"{k[0]}-{k[1]}": v for k, v in PROB.items()},
           "t_hasard_median": float(np.median(tt)),
           "t_hasard_p95": float(np.percentile(tt, 95)),
           "classement": RANK},
          open(os.path.join(WORK, "classement.json"), "w"), indent=1)
print("\n-> travail3/classement.json")
