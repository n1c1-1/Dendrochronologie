"""Correction d'un biais de MA methode.

Compter les concordances en valeur absolue favorise les periodes ou le
referentiel est dense (83 series vers 1400, 14 seulement vers 1650) :
une date du XVIIe ne peut mecaniquement jamais atteindre le seuil.

On remplace par un TEST BINOMIAL : a chaque position, quelle est la
probabilite d'observer 'nb' concordances sur 'nser' series testees, si les
concordances etaient dues au hasard ? Le score devient comparable d'une
periode a l'autre.
"""
import os, json, glob, re, itertools
import numpy as np
from scipy.stats import binom
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(9)
MINOV, TS = 45, 3.5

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
NY = Y1-Y0+1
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

def balayage(w, cols=None):
    x = diflog(w); sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x)
    use = np.arange(IDX.shape[1]) if cols is None else np.asarray(cols)
    nb = np.zeros(NY, int); ns = np.zeros(NY, int); gl = np.zeros(NY)
    qui = {}
    for o in range(NY-n+1):
        seg = IDX[o:o+n, use]; m = np.isfinite(seg)
        good = np.flatnonzero(m.sum(axis=0) >= MINOV)
        if not len(good): continue
        c = 0; lst = []
        for jj in good:
            mm = m[:, jj]; a_ = x[mm]; b_ = seg[mm, jj]
            if a_.std() < 1e-9 or b_.std() < 1e-9: continue
            r = np.clip(np.corrcoef(a_, b_)[0, 1], -.999999, .999999)
            nn = int(mm.sum()); t = r*np.sqrt(nn-2)/np.sqrt(1-r*r)
            if t >= TS: c += 1; lst.append((float(t), int(use[jj])))
        nb[o] = c; ns[o] = len(good); qui[o] = lst
        sg = SGN[o:o+n-1, use]
        mg = np.isfinite(sg) & np.isfinite(sx[:, None])
        tt = mg.sum()
        gl[o] = 100.0*((sg == sx[:, None]) & mg).sum()/tt if tt > 30 else 0.0
    return nb, ns, gl, qui

# ---- p0 : probabilite qu'une paire quelconque donne t>=3.5 par hasard ----
print("estimation de p0 (taux de concordance du hasard)...")
tot = hit = 0
for _ in range(60):
    w = np.exp(rng.normal(0, .45, 72))*127
    nb, ns, _, _ = balayage(w)
    m = ns > 0
    hit += nb[m].sum(); tot += ns[m].sum()
P0 = hit/tot
print(f"  p0 = {P0:.4f}  ({hit} concordances sur {tot} essais)")

def score(nb, ns):
    """-log10 de la p-value binomiale a chaque position"""
    out = np.zeros(NY)
    m = ns >= 8
    pv = binom.sf(nb[m]-1, ns[m], P0)
    out[m] = -np.log10(np.clip(pv, 1e-300, 1))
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
print(f"\n=== POUTRE 3 — score binomial, {len(VAR)} variantes ===")
print(f"{'-log10(p)':>10}{'nb':>5}{'nser':>6}{'GLK':>7}{'debut':>7}{'fin':>7}   retires")
RES = []
for c in VAR:
    w = serie(c)
    nb, ns, gl, qui = balayage(w)
    sc = score(nb, ns)
    b = int(np.argmax(sc))
    RES.append(dict(sc=float(sc[b]), nb=int(nb[b]), ns=int(ns[b]), glk=float(gl[b]),
                    debut=Y0+b, fin=Y0+b+len(w), retires=list(map(int, c)),
                    n=len(w)+1, scv=sc, qui=qui.get(b, [])))
RES.sort(key=lambda d: -d["sc"])
for r in RES[:14]:
    print(f"{r['sc']:>10.2f}{r['nb']:>5}{r['ns']:>6}{r['glk']:>7.1f}"
          f"{r['debut']:>7}{r['fin']:>7}   {r['retires'] or '(aucun)'}")

# ---- seuil : meilleur score obtenu par des series aleatoires ----
print(f"\nseuil de hasard (meilleur score binomial d'une serie aleatoire)...")
sim = []
for _ in range(120):
    w = np.exp(rng.normal(0, .45, 72))*127
    nb, ns, _, _ = balayage(w)
    sim.append(score(nb, ns).max())
sim = np.array(sim)
S95 = float(np.percentile(sim, 95))
print(f"  median {np.median(sim):.2f} | 95e {S95:.2f} | 99e "
      f"{np.percentile(sim,99):.2f} | max {sim.max():.2f}")

b = RES[0]
ok = b["sc"] > S95
print(f"\n=== RESULTAT ===")
print(f"  {b['debut']} - {b['fin']}  ({b['n']} cernes, retires {b['retires'] or 'aucun'})")
print(f"  {b['nb']} concordances sur {b['ns']} series  ->  "
      f"-log10(p) = {b['sc']:.2f}   (seuil hasard {S95:.2f})")
print(f"  GLK {b['glk']:.1f} %")
print(f"  -> {'DATE' if ok else 'insuffisant'}")
if b["qui"]:
    for t, j in sorted(b["qui"], reverse=True)[:8]:
        print(f"     t={t:>5.2f}  {NOMS[j]:<20} ({FILES[j]})")

json.dump({"debut": int(b["debut"]), "fin": int(b["fin"]), "score": b["sc"],
           "seuil": S95, "nb": b["nb"], "ns": b["ns"], "glk": b["glk"],
           "retires": b["retires"], "retenu": bool(ok), "p0": float(P0)},
          open(os.path.join(WORK, "binomial.json"), "w"), indent=1)

fig, ax = plt.subplots(figsize=(16, 5))
yr = np.arange(Y0, Y0+len(b["scv"]))
ax.plot(yr, b["scv"], lw=.8, color="#3b6ea5")
ax.axhline(S95, color="#c1443c", ls="--", label=f"hasard 95 % ({S95:.2f})")
ax.plot(b["debut"], b["sc"], "o", color="#c1443c", ms=9)
ax.set_xlabel("annee du 1er cerne"); ax.set_ylabel("-log10(p) binomial")
ax.legend(); ax.grid(alpha=.3)
ax.set_title("Poutre 3 — score binomial, comparable d'une periode a l'autre",
             fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "binomial.png"), dpi=110)
print("-> diagnostic/binomial.png")
