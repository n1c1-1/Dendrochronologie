"""Datation de la poutre 3 contre ITRDB (chene Europe de l'Ouest) + Lot.

Methode validee : indexation diflog, consensus serie par serie, score binomial
(comparable quelle que soit la densite du referentiel), Gleichlaufigkeit.
"""
import os, json, glob, re, itertools
import numpy as np
from scipy.stats import binom
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
ITR = os.path.join(PROJ, "referentiel_itrdb")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(2026)
MINOV, TS = 45, 3.5

# ------------------------------------------------------------ lecture Tucson
def lire_rwl(path):
    """retourne {id: (annee_debut, [largeurs])} — format Tucson standard"""
    series = {}
    for ln in open(path, encoding="latin-1", errors="replace"):
        if len(ln) < 13: continue
        sid = ln[:8].strip()
        if not sid or sid.lower().startswith(("#", "title", "site")): continue
        try: dec = int(ln[8:12])
        except ValueError: continue
        if not (-2000 < dec < 2100): continue
        vals = []
        for k in range(12, len(ln.rstrip("\n")), 6):
            ch = ln[k:k+6].strip()
            if not ch: continue
            try: vals.append(int(ch))
            except ValueError: break
        if not vals: continue
        series.setdefault(sid, []).append((dec, vals))
    out = {}
    for sid, ch in series.items():
        ch.sort()
        dec0, v0 = ch[0]
        debut = dec0 + (10-len(v0)) if len(v0) < 10 else dec0
        flat = [x for _, vs in ch for x in vs]
        while flat and flat[-1] in (999, -9999, 9999):
            flat.pop()
        if len(flat) >= 40 and min(flat) > 0:
            out[sid] = (debut, flat)
    return out

def charger_itrdb():
    S = []
    for f in sorted(glob.glob(os.path.join(ITR, "*.rwl"))):
        if f.endswith("-noaa.rwl"): continue
        try: d = lire_rwl(f)
        except Exception: continue
        for sid, (deb, v) in d.items():
            if 800 <= deb <= 2000 and len(v) >= 40:
                S.append({"name": sid, "file": os.path.basename(f),
                          "ORI": deb, "vals": v})
    return S

def charger_lot():
    S = []
    for p in sorted(glob.glob(os.path.join(D46, "*.txt"))):
        txt = open(p, encoding="utf-8", errors="replace").read()
        for b in re.split(r"(?m)^\.\s+", txt)[1:]:
            rec = {"file": "LOT_"+os.path.basename(p),
                   "name": b.splitlines()[0].strip()}
            for k in ("ESP", "LON", "ORI"):
                m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
                if m: rec[k] = m.group(1)
            m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
            if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
            if (rec.get("vals") and rec.get("ESP") == "QU" and rec.get("ORI")
                    and len(rec["vals"]) == int(rec.get("LON", -1))
                    and min(rec["vals"]) > 0):
                rec["ORI"] = int(rec["ORI"]); S.append(rec)
    return S

LOT = charger_lot(); ITRS = charger_itrdb()
print(f"Lot   : {len(LOT)} series")
print(f"ITRDB : {len(ITRS)} series de chene "
      f"({len(set(s['file'] for s in ITRS))} sites)")
S = LOT + ITRS
if not S: raise SystemExit("aucune serie")
Y0 = min(int(s["ORI"]) for s in S); Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1
print(f"corpus reuni : {len(S)} series, {Y0}-{Y1}")
FILES = np.array([s["file"] for s in S]); NOMS = [s["name"] for s in S]

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[0.0], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan)
SGN = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    b = diflog(v); IDX[a:a+len(b), j] = b
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
DEPTH = np.isfinite(IDX).sum(axis=1)
print(f"profondeur : max {DEPTH.max()} series (annee {Y0+int(DEPTH.argmax())})")
for a in range(1000, 1900, 100):
    i0, i1 = max(0, a-Y0), min(NY, a+100-Y0)
    if i1 > i0: print(f"   {a}-{a+99} : {DEPTH[i0:i1].mean():.0f} series")

# versions "remplies" pour le calcul matriciel
IDX0 = np.nan_to_num(IDX); MSK = np.isfinite(IDX).astype(np.float64)
SGN0 = np.nan_to_num(SGN); MSG = np.isfinite(SGN).astype(np.float64)

def balayage(w):
    """toutes les correlations en calcul matriciel : ~200x plus rapide"""
    x = diflog(w); sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY, int); ns = np.zeros(NY, int); gl = np.zeros(NY)
    qui = {}
    for o in range(NY-n+1):
        M = MSK[o:o+n]                      # (n, J)
        cnt = M.sum(axis=0)
        good = cnt >= MINOV
        ns[o] = int(good.sum())
        if ns[o] < 5: continue
        Y = IDX0[o:o+n]
        sx_ = (x[:, None]*M).sum(axis=0)
        sy_ = Y.sum(axis=0)
        sxx = ((x*x)[:, None]*M).sum(axis=0)
        syy = (Y*Y).sum(axis=0)
        sxy = (x[:, None]*Y).sum(axis=0)
        num = cnt*sxy - sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx - sx_**2, 1e-12)
                      * np.maximum(cnt*syy - sy_**2, 1e-12))
        r = np.clip(np.where(den > 0, num/den, 0.0), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
        hit = good & (t >= TS)
        nb[o] = int(hit.sum())
        qui[o] = [(float(t[j]), int(j)) for j in np.flatnonzero(hit)]
        G = MSG[o:o+m1]
        acc = ((SGN0[o:o+m1] == sx[:, None]) * G).sum()
        tot = G.sum()
        gl[o] = 100.0*acc/tot if tot > 30 else 0.0
    return nb, ns, gl, qui

print("\nestimation du taux de concordance du hasard...")
hit = tot = 0
for _ in range(25):
    w = np.exp(rng.normal(0, .45, 72))*127
    nb, ns, _, _ = balayage(w)
    m = ns > 0; hit += nb[m].sum(); tot += ns[m].sum()
P0 = hit/max(tot, 1)
print(f"  p0 = {P0:.4f}")

def score(nb, ns):
    out = np.zeros(NY); m = ns >= 8
    out[m] = -np.log10(np.clip(binom.sf(nb[m]-1, ns[m], P0), 1e-300, 1))
    return out

P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
def serie(ret):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    return np.diff(pos[keep])*10

VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
print(f"\n=== POUTRE 3 sur le corpus reuni — {len(VAR)} variantes ===")
print(f"{'-log10(p)':>10}{'nb':>5}{'nser':>6}{'GLK':>7}{'debut':>7}{'fin':>7}   retires")
RES = []
for c in VAR:
    w = serie(c)
    nb, ns, gl, qui = balayage(w)
    sc = score(nb, ns); b = int(np.argmax(sc))
    RES.append(dict(sc=float(sc[b]), nb=int(nb[b]), ns=int(ns[b]),
                    glk=float(gl[b]), debut=Y0+b, fin=Y0+b+len(w),
                    retires=list(map(int, c)), n=len(w)+1, scv=sc,
                    qui=qui.get(b, [])))
RES.sort(key=lambda d: -d["sc"])
for r in RES[:14]:
    print(f"{r['sc']:>10.2f}{r['nb']:>5}{r['ns']:>6}{r['glk']:>7.1f}"
          f"{r['debut']:>7}{r['fin']:>7}   {r['retires'] or '(aucun)'}")

print("\nseuil de hasard...")
sim = []
for _ in range(60):
    w = np.exp(rng.normal(0, .45, 72))*127
    nb, ns, _, _ = balayage(w)
    sim.append(score(nb, ns).max())
sim = np.array(sim); S95 = float(np.percentile(sim, 95))
print(f"  median {np.median(sim):.2f} | 95e {S95:.2f} | max {sim.max():.2f}")

b = RES[0]; ok = b["sc"] > S95 and b["glk"] >= 62
print(f"\n=== RESULTAT ===")
print(f"  {b['debut']} - {b['fin']}  ({b['n']} cernes, retires {b['retires'] or 'aucun'})")
print(f"  {b['nb']} concordances / {b['ns']}  ->  -log10(p) = {b['sc']:.2f} "
      f"(seuil {S95:.2f})")
print(f"  GLK {b['glk']:.1f} %")
print(f"  -> {'DATE' if ok else 'insuffisant'}")
for t, j in sorted(b["qui"], reverse=True)[:12]:
    print(f"     t={t:>5.2f}  {NOMS[j]:<18} {FILES[j]}")

json.dump({"debut": int(b["debut"]), "fin": int(b["fin"]), "score": b["sc"],
           "seuil": S95, "nb": b["nb"], "ns": b["ns"], "glk": b["glk"],
           "retires": b["retires"], "retenu": bool(ok),
           "n_series_corpus": len(S), "n_itrdb": len(ITRS)},
          open(os.path.join(WORK, "date_itrdb.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 8), sharex=True)
yr = np.arange(Y0, Y0+len(b["scv"]))
ax[0].plot(yr, b["scv"], lw=.7, color="#3b6ea5")
ax[0].axhline(S95, color="#c1443c", ls="--", label=f"hasard 95 % ({S95:.1f})")
ax[0].plot(b["debut"], b["sc"], "o", color="#c1443c", ms=9)
ax[0].set_ylabel("-log10(p)"); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title(f"Poutre 3 — corpus reuni : Lot + ITRDB ({len(S)} series)",
                fontweight="bold")
ax[1].plot(yr, DEPTH[:len(yr)], lw=.7, color="#4a8c5f")
ax[1].set_ylabel("series disponibles"); ax[1].set_xlabel("annee")
ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "date_itrdb.png"), dpi=110)
print("-> diagnostic/date_itrdb.png")
