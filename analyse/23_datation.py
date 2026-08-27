"""Etape 11 : cross-dating des series mesurees contre le referentiel du Lot."""
import os, json, glob, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")

# ---------- referentiel ----------
def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {}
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
Y0 = min(int(s["ORI"]) for s in S)
Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1; YEARS = np.arange(Y0, Y1+1)

def bp(v, w=5):
    v = np.asarray(v, float)
    if len(v) < w+2: return None
    mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm, 1e-3, None))

M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = bp(s["vals"])
    M[a:a+len(b), j] = b
with np.errstate(invalid="ignore"):
    MASTER = np.nanmean(M, axis=1)
DEPTH = np.isfinite(M).sum(axis=1)
MASTER[DEPTH < 3] = np.nan
print(f"referentiel : {len(S)} series, {Y0}-{Y1}, "
      f"{np.isfinite(MASTER).sum()} annees utilisables")

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 30: return np.nan, n
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan, n
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r), n

def slide(x, minov_frac=0.9):
    n = len(x); ts = np.full(NY, np.nan)
    for o in range(NY-n+1):
        seg = MASTER[o:o+n]
        if np.isfinite(seg).sum() < minov_frac*n: continue
        t, _ = tval(x, seg)
        ts[o] = t
    return ts

# ---------- series mesurees ----------
series = json.load(open(os.path.join(WORK, "series.json")))
res = {}
print(f"\n{'rayon':<6}{'n':>4}{'t_max':>8}{'annee fin':>11}{'2e t':>8}"
      f"{'marge':>8}   verdict")
fig, axes = plt.subplots(len(series), 1, figsize=(16, 2.3*len(series)), sharex=True)
for ax, (nom, d) in zip(axes, series.items()):
    w = np.array(d["widths"], float)
    if len(w) < 40:
        print(f"{nom:<6}{len(w):>4}   serie trop courte"); continue
    x = bp(w)
    ts = slide(x)
    if np.all(np.isnan(ts)):
        print(f"{nom:<6}{len(w):>4}   aucun recouvrement"); continue
    best = int(np.nanargmax(ts)); tb = float(ts[best])
    mk = np.ones(NY, bool); mk[max(0, best-5):best+6] = False
    t2 = float(np.nanmax(np.where(mk, ts, np.nan)))
    fin = Y0+best+len(w)-1
    verdict = ("DATE" if tb >= 5 and tb-t2 >= 2 else
               "possible" if tb >= 5 else
               "piste" if tb >= 4 else "rien")
    res[nom] = {"n": len(w), "t": tb, "t2": t2, "fin": int(fin),
                "debut": int(Y0+best), "verdict": verdict}
    print(f"{nom:<6}{len(w):>4}{tb:>8.2f}{fin:>11}{t2:>8.2f}{tb-t2:>8.2f}   {verdict}")
    ax.plot(YEARS[:len(ts)]+len(w)-1, ts, lw=.8, color="#3b6ea5")
    ax.axhline(5, color="#c1443c", ls="--", lw=1)
    ax.axhline(4, color="#e0a33a", ls=":", lw=1)
    ax.plot(fin, tb, "o", color="#c1443c", ms=6)
    ax.set_ylabel(f"{nom}\nt"); ax.grid(alpha=.3)
axes[-1].set_xlabel("annee du dernier cerne (position d'essai)")
axes[0].set_title("Cross-dating contre le referentiel du Lot (46DENDRO) — "
                  "t de Baillie-Pilcher a chaque position", fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "crossdating.png"), dpi=100)

# accord entre rayons ?
fins = [r["fin"] for r in res.values() if r["t"] >= 4]
print(f"\nannees de fin proposees (t>=4) : {sorted(fins)}")
if len(fins) >= 2:
    from collections import Counter
    cc = Counter(fins)
    print("  accords :", [f"{y} x{n}" for y, n in cc.most_common() if n > 1] or "aucun")
json.dump(res, open(os.path.join(WORK, "datation.json"), "w"), indent=1)
print("-> diagnostic/crossdating.png")
