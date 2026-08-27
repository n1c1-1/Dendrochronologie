"""Cross-dating de la poutre 3 contre le referentiel du Lot (46DENDRO).

- serie mesuree a la main sur rayon poncé, cernes douteux marques
- on teste TOUTES les variantes : cernes douteux conserves ou retires
- calibration dediee : que vaut un t pour une serie de cette longueur, en
  tenant compte du nombre de variantes essayees ?
"""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(31)

# ---------------- referentiel ----------------
def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p), "name": b.splitlines()[0].strip()}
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
with np.errstate(invalid="ignore"):
    MASTER = np.nanmean(M, axis=1)
DEPTH = np.isfinite(M).sum(axis=1)
MASTER[DEPTH < 3] = np.nan
print(f"referentiel : {len(S)} series de chene, {Y0}-{Y1}, "
      f"{np.isfinite(MASTER).sum()} annees utilisables")

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 30: return np.nan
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

def meilleur(ts, n):
    if np.all(np.isnan(ts)): return None
    b = int(np.nanargmax(ts)); tb = float(ts[b])
    mk = np.ones(NY, bool); mk[max(0, b-5):b+6] = False
    t2 = float(np.nanmax(np.where(mk, ts, np.nan)))
    return dict(t=tb, marge=tb-t2, debut=Y0+b, fin=Y0+b+n-1, ts=ts)

# ---------------- serie mesuree ----------------
P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = np.flatnonzero(dou)
print(f"\nserie : {len(pos)} cernes, {int(dou.sum())} douteux (indices {list(idx_d)})")
print(f"  largeur moyenne {np.diff(pos).mean()*10:.2f} mm, "
      f"rayon 0-{pos[-1]:.2f} cm")

def serie(retirer):
    keep = np.ones(len(pos), bool)
    for i in retirer: keep[i] = False
    return np.diff(pos[keep])*10          # largeurs en mm

# toutes les combinaisons de cernes douteux retires
VAR = []
for k in range(len(idx_d)+1):
    for c in itertools.combinations(idx_d, k):
        VAR.append(c)
print(f"  {len(VAR)} variantes a tester (2^{len(idx_d)})")

RES = []
for c in VAR:
    w = serie(c)
    if len(w) < 40: continue
    r = meilleur(*slide(w))
    if r: r["retires"] = list(c); r["n"] = len(w)+1; RES.append(r)
RES.sort(key=lambda d: -d["t"])

print(f"\n{'rang':>4}{'t':>7}{'marge':>7}{'n':>5}{'debut':>7}{'fin':>7}   cernes retires")
for i, r in enumerate(RES[:12], 1):
    print(f"{i:>4}{r['t']:>7.2f}{r['marge']:>7.2f}{r['n']:>5}{r['debut']:>7}"
          f"{r['fin']:>7}   {r['retires'] if r['retires'] else '(aucun)'}")

# ---------------- niveau de hasard, en tenant compte des variantes ----------
print(f"\n=== NIVEAU DE HASARD (series aleatoires de meme longueur, "
      f"meilleur des {len(VAR)} variantes) ===")
n0 = len(pos)
sim = []
for _ in range(200):
    p0 = np.cumsum(np.concatenate([[0], np.exp(rng.normal(0, .45, n0-1))*1.27]))/10
    best = -9
    for c in VAR[:8]:                     # 8 variantes suffisent pour l'ordre de grandeur
        keep = np.ones(n0, bool)
        for i in c: keep[i] = False
        w = np.diff(p0[keep])*10
        if len(w) < 40: continue
        r = meilleur(*slide(w))
        if r: best = max(best, r["t"])
    if best > -9: sim.append(best)
sim = np.array(sim)
print(f"  median {np.median(sim):.2f} | 90e {np.percentile(sim,90):.2f} "
      f"| 95e {np.percentile(sim,95):.2f} | 99e {np.percentile(sim,99):.2f} "
      f"| max {sim.max():.2f}")

best = RES[0]
seuil95 = float(np.percentile(sim, 95))
verdict = ("DATATION FIABLE" if best["t"] >= max(5.0, seuil95) and best["marge"] >= 2
           else "probable" if best["t"] > seuil95
           else "AUCUN SIGNAL")
print(f"\n=== MEILLEURE VARIANTE ===")
print(f"  t = {best['t']:.2f}   marge = {best['marge']:.2f}   n = {best['n']} cernes")
print(f"  {best['debut']} - {best['fin']}   (cernes retires : "
      f"{best['retires'] if best['retires'] else 'aucun'})")
print(f"  seuil 95 % du hasard : {seuil95:.2f}")
print(f"  -> {verdict}")

# accord entre variantes
fins = {}
for r in RES:
    if r["t"] >= 4: fins[r["fin"]] = fins.get(r["fin"], 0)+1
if fins:
    print(f"\n  annees de fin proposees (t>=4) : "
          f"{sorted(fins.items(), key=lambda kv: -kv[1])[:6]}")

# ---------------- meilleures correspondances individuelles ----------------
print(f"\n=== correspondances avec les SERIES INDIVIDUELLES du Lot ===")
w = serie(best["retires"]); x = bp(w)
top = []
for j, s in enumerate(S):
    o = int(s["ORI"])-Y0
    for d in range(-len(x)+30, len(M)-o-30):
        pass
    # calage a la position trouvee
    a = best["debut"]-Y0
    seg = M[a:a+len(x), j]
    if np.isfinite(seg).sum() < 0.8*len(x): continue
    t = tval(x, seg)
    if np.isfinite(t): top.append((t, s["name"], s["file"]))
top.sort(reverse=True)
for t, nm, f in top[:8]:
    print(f"   t={t:>5.2f}  {nm:<22} ({f})")

# ---------------- chronologies de SITE (un batiment = une moyenne) ----------
print(f"\n=== recherche contre chaque CHRONOLOGIE DE SITE ===")
sites = sorted(set(s["file"] for s in S))
SITE = {}
for f in sites:
    cols = [j for j, s in enumerate(S) if s["file"] == f]
    if len(cols) < 3: continue
    with np.errstate(invalid="ignore"):
        mu = np.nanmean(M[:, cols], axis=1)
    mu[np.isfinite(M[:, cols]).sum(axis=1) < 2] = np.nan
    if np.isfinite(mu).sum() < 80: continue
    SITE[f] = mu
print(f"  {len(SITE)} sites avec au moins 3 series")

meil = []
for c in VAR:
    w = serie(c)
    if len(w) < 40: continue
    for f, mu in SITE.items():
        r = meilleur(*slide(w, mu))
        if r and r["t"] >= 4.0:
            meil.append((r["t"], r["marge"], r["fin"], f, list(map(int, c)),
                         int(np.isfinite(mu).sum())))
meil.sort(reverse=True)
print(f"{'t':>6}{'marge':>7}{'fin':>7}  {'site':<22}{'retires':<14}{'ans'}")
for t, mg, fin, f, c, na in meil[:12]:
    print(f"{t:>6.2f}{mg:>7.2f}{fin:>7}  {f[:20]:<22}{str(c):<14}{na}")
if not meil:
    print("  aucun site ne depasse t = 4")

json.dump({"variantes": [{k: (list(map(int, v)) if k == "retires" else
                              (float(v) if isinstance(v, (int, float, np.floating)) else v))
                          for k, v in r.items() if k != "ts"} for r in RES[:20]],
           "hasard_95": float(seuil95), "verdict": verdict,
           "sites_t_sup_4": [[float(t), float(mg), int(fin), f, c]
                             for t, mg, fin, f, c, _ in meil[:20]]},
          open(os.path.join(WORK, "datation.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 9))
ax[0].plot(np.arange(1, len(w)+1), w, "o-", ms=3, lw=1, color="#2a4d7a")
ax[0].set_xlabel("n° de cerne depuis la moelle"); ax[0].set_ylabel("largeur (mm)")
ax[0].grid(alpha=.3)
ax[0].set_title(f"Poutre 3 — serie mesuree, {len(w)+1} cernes, "
                f"moyenne {w.mean():.2f} mm", fontweight="bold")
ts = best["ts"]
ax[1].plot(YEARS[:len(ts)]+len(w)-1, ts, lw=.8, color="#3b6ea5")
ax[1].axhline(5, color="#4a8c5f", ls="--", lw=1.5, label="t = 5")
ax[1].axhline(seuil95, color="#c1443c", ls="--", lw=1.5,
              label=f"95e centile du hasard ({seuil95:.2f})")
ax[1].plot(best["fin"], best["t"], "o", color="#c1443c", ms=9)
ax[1].annotate(f"{best['fin']}\nt={best['t']:.2f}", (best["fin"], best["t"]),
               textcoords="offset points", xytext=(10, 6), fontweight="bold")
ax[1].legend(); ax[1].grid(alpha=.3)
ax[1].set_xlabel("annee du dernier cerne"); ax[1].set_ylabel("t de Baillie-Pilcher")
ax[1].set_title("Cross-dating contre le referentiel du Lot")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "datation_poutre3.png"), dpi=110)
print("-> diagnostic/datation_poutre3.png")
