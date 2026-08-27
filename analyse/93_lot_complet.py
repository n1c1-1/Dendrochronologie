"""Recherche exhaustive sur le LOT SEUL.

Nouveautes par rapport aux essais precedents :
  - ROGNAGE de la serie (cernes juvenils pres de la moelle, cernes externes)
  - Gleichlaufigkeit calculee SERIE PAR SERIE avec les ex aequo a 0.5
    (norme dendro), puis moyennee — et non plus en vrac
  - premier element de diflog neutralise (il etait artificiellement nul)
  - critere combine : t eleve ET GLK elevee sur les MEMES series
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
rng = np.random.default_rng(4242)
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
NOMS = [s["name"] for s in S]; FILES = np.array([s["file"] for s in S])
print(f"Lot : {len(S)} series de chene, {Y0}-{Y1}")

def diflog(v):
    """difference de log ; le 1er element n'a pas de sens -> NaN"""
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan)
SGN = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    b = diflog(v); IDX[a:a+len(b), j] = b
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
MSK = np.isfinite(IDX); IDX0 = np.nan_to_num(IDX)
MSG = np.isfinite(SGN); SGN0 = np.nan_to_num(SGN)

def balayage(w):
    """t et GLK par serie, a chaque position"""
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY, int); ns = np.zeros(NY, int)
    glm = np.zeros(NY); tmax = np.zeros(NY); qui = {}
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        cnt = M.sum(axis=0).astype(float)
        good = cnt >= MINOV
        ns[o] = int(good.sum())
        if ns[o] < 3: continue
        Y = IDX0[o:o+n]*M
        Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0)
        sxy = (Xm*Y).sum(0)
        num = cnt*sxy - sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)
                      * np.maximum(cnt*syy-sy_**2, 1e-12))
        r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
        # GLK par serie, ex aequo comptes 0.5 (norme dendro)
        G = MSG[o:o+m1]
        eg = (SGN0[o:o+m1] == sx[:, None])
        tie = (SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float) + 0.5*tie.astype(float))*G
        tot = G.sum(axis=0)
        glk = np.where(tot > 25, 100.0*acc.sum(axis=0)/np.maximum(tot, 1), 0.0)
        hit = good & (t >= TS)
        nb[o] = int(hit.sum())
        tmax[o] = float(t[good].max()) if good.any() else 0.0
        glm[o] = float(glk[hit].mean()) if hit.any() else float(glk[good].mean())
        qui[o] = [(float(t[j]), float(glk[j]), int(j)) for j in np.flatnonzero(hit)]
    return nb, ns, glm, tmax, qui

P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]

def serie(ret, d0, d1):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    p = pos[keep]
    p = p[d0:len(p)-d1] if d1 else p[d0:]
    return np.diff(p)*10

print(f"\n=== balayage : {len(VAR)} variantes x rognages ===")
print(f"{'nb':>4}{'nser':>6}{'GLK':>7}{'t max':>7}{'n':>5}{'debut':>7}{'fin':>7}"
      f"  rogne(deb,fin)  retires")
RES = []
for c in VAR:
    for d0 in (0, 5, 10, 15):
        for d1 in (0, 3, 6):
            w = serie(c, d0, d1)
            if len(w) < 48: continue
            nb, ns, glm, tmax, qui = balayage(w)
            # on retient la position au meilleur compromis nb puis GLK
            sc = nb + glm/1000.0
            b = int(np.argmax(sc))
            if ns[b] < 5: continue
            RES.append(dict(nb=int(nb[b]), ns=int(ns[b]), glk=float(glm[b]),
                            tmax=float(tmax[b]), n=len(w)+1,
                            debut=Y0+b+d0, fin=Y0+b+d0+len(w),
                            d0=d0, d1=d1, retires=list(map(int, c)),
                            qui=qui.get(b, [])))
RES.sort(key=lambda d: (-d["glk"], -d["nb"]))
print("--- classes par GLK ---")
for r in RES[:12]:
    print(f"{r['nb']:>4}{r['ns']:>6}{r['glk']:>7.1f}{r['tmax']:>7.2f}{r['n']:>5}"
          f"{r['debut']:>7}{r['fin']:>7}   ({r['d0']},{r['d1']})   {r['retires'] or '-'}")
RES2 = sorted(RES, key=lambda d: (-d["nb"], -d["glk"]))
print("--- classes par nb de concordances ---")
for r in RES2[:12]:
    print(f"{r['nb']:>4}{r['ns']:>6}{r['glk']:>7.1f}{r['tmax']:>7.2f}{r['n']:>5}"
          f"{r['debut']:>7}{r['fin']:>7}   ({r['d0']},{r['d1']})   {r['retires'] or '-'}")

print(f"\n=== seuils de hasard (memes rognages, series aleatoires) ===")
snb = []; sgl = []
for _ in range(80):
    w = np.exp(rng.normal(0, .45, 66))*127
    nb, ns, glm, tmax, _ = balayage(w)
    sc = nb + glm/1000.0; b = int(np.argmax(sc))
    snb.append(nb[b]); sgl.append(glm[b])
snb = np.array(snb); sgl = np.array(sgl)
print(f"  nb  : median {np.median(snb):.0f} | 95e {np.percentile(snb,95):.0f} "
      f"| max {snb.max():.0f}")
print(f"  GLK : median {np.median(sgl):.1f} | 95e {np.percentile(sgl,95):.1f} "
      f"| max {sgl.max():.1f}")
S_NB, S_GL = float(np.percentile(snb, 95)), float(np.percentile(sgl, 95))

cands = [r for r in RES if r["nb"] > S_NB and r["glk"] > S_GL]
print(f"\n=== candidats depassant LES DEUX seuils "
      f"(nb>{S_NB:.0f} et GLK>{S_GL:.1f}) : {len(cands)} ===")
for r in sorted(cands, key=lambda d: -(d["nb"]+d["glk"]/100))[:8]:
    print(f"  {r['debut']}-{r['fin']}  nb={r['nb']}/{r['ns']}  GLK={r['glk']:.1f}  "
          f"t max={r['tmax']:.2f}  rogne ({r['d0']},{r['d1']})  retires {r['retires'] or '-'}")
    for t, g, j in sorted(r["qui"], reverse=True)[:5]:
        print(f"      t={t:>5.2f}  GLK={g:>5.1f}  {NOMS[j]:<20} {FILES[j]}")
if not cands:
    print("  aucun")
    b = RES[0]
    print(f"\n  meilleur GLK obtenu : {b['glk']:.1f} % a {b['debut']}-{b['fin']} "
          f"(seuil {S_GL:.1f})")

json.dump({"seuil_nb": S_NB, "seuil_glk": S_GL,
           "top_glk": [{k: v for k, v in r.items() if k != "qui"} for r in RES[:10]],
           "top_nb": [{k: v for k, v in r.items() if k != "qui"} for r in RES2[:10]],
           "candidats": len(cands)},
          open(os.path.join(WORK, "lot_complet.json"), "w"), indent=1)
print("\n-> travail4/lot_complet.json")
