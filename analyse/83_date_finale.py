"""Datation finale de la poutre 3, avec la methode validee a 62 %.

indexation : difference de log (diflog)  |  consensus sur les 271 series
recouvrement minimal 45 cernes  |  variantes de cernes douteux
Criteres : nombre de series concordantes + Gleichlaufigkeit, chacun compare
a son seuil de hasard mesure.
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
rng = np.random.default_rng(101)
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
print(f"corpus : {len(S)} series, {Y0}-{Y1}")

def analyse(w, cols=None):
    x = diflog(w); sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x)
    use = np.arange(IDX.shape[1]) if cols is None else np.asarray(cols)
    nb = np.zeros(NY); tm = np.zeros(NY); gl = np.zeros(NY); ns = np.zeros(NY)
    det = {}
    for o in range(NY-n+1):
        seg = IDX[o:o+n, use]; m = np.isfinite(seg)
        good = np.flatnonzero(m.sum(axis=0) >= MINOV)
        if not len(good): continue
        ts = []; qui = []
        for jj in good:
            mm = m[:, jj]; a_ = x[mm]; b_ = seg[mm, jj]
            if a_.std() < 1e-9 or b_.std() < 1e-9: continue
            r = np.clip(np.corrcoef(a_, b_)[0, 1], -.999999, .999999)
            nn = int(mm.sum()); t = r*np.sqrt(nn-2)/np.sqrt(1-r*r)
            ts.append(t)
            if t >= TS: qui.append((float(t), int(use[jj])))
        if not ts: continue
        ts = np.array(ts)
        nb[o] = len(qui); tm[o] = ts.mean(); ns[o] = len(ts)
        det[o] = qui
        sg = SGN[o:o+n-1, use]
        mg = np.isfinite(sg) & np.isfinite(sx[:, None])
        tot = mg.sum()
        gl[o] = 100.0*((sg == sx[:, None]) & mg).sum()/tot if tot > 30 else 0.0
    b = int(np.argmax(nb))
    return dict(pos=b, debut=Y0+b, fin=Y0+b+n-1, nb=int(nb[b]), tmoy=float(tm[b]),
                glk=float(gl[b]), nser=int(ns[b]), nbv=nb, glv=gl,
                qui=det.get(b, []))

# ---------------- seuils de hasard ----------------
P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
def serie(ret):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    return np.diff(pos[keep])*10
N0 = len(serie([]))

print(f"\nseuils de hasard (series aleatoires de {N0} cernes)...")
snb = []; sgl = []
for _ in range(150):
    w = np.exp(rng.normal(0, .45, N0))*127
    r = analyse(w); snb.append(r["nb"]); sgl.append(r["glk"])
snb = np.array(snb); sgl = np.array(sgl)
S_NB = float(np.percentile(snb, 95)); S_GL = float(np.percentile(sgl, 95))
print(f"  concordances : median {np.median(snb):.0f}, 95e {S_NB:.0f}, "
      f"99e {np.percentile(snb,99):.0f}, max {snb.max():.0f}")
print(f"  GLK : median {np.median(sgl):.1f} %, 95e {S_GL:.1f} %")

# ---------------- toutes les variantes ----------------
VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
print(f"\n=== POUTRE 3 — {len(pos)} cernes, {len(VAR)} variantes ===")
print(f"{'nb':>4}{'GLK':>7}{'t moy':>7}{'debut':>7}{'fin':>7}{'nser':>6}   retires")
RES = []
for c in VAR:
    w = serie(c)
    if len(w) < MINOV: continue
    r = analyse(w); r["retires"] = list(map(int, c)); r["n"] = len(w)+1
    RES.append(r)
RES.sort(key=lambda d: (-d["nb"], -d["glk"]))
for r in RES[:14]:
    flag = "  <<<" if (r["nb"] > S_NB and r["glk"] > S_GL) else ""
    print(f"{r['nb']:>4}{r['glk']:>7.1f}{r['tmoy']:>7.2f}{r['debut']:>7}"
          f"{r['fin']:>7}{r['nser']:>6}   {r['retires'] or '(aucun)'}{flag}")

b = RES[0]
ok = b["nb"] > S_NB and b["glk"] > S_GL
print(f"\n=== RESULTAT ===")
print(f"  calage : {b['debut']} - {b['fin']}  ({b['n']} cernes, "
      f"retires {b['retires'] or 'aucun'})")
print(f"  {b['nb']} series concordantes / {b['nser']}   (seuil hasard {S_NB:.0f})")
print(f"  GLK {b['glk']:.1f} %   (seuil hasard {S_GL:.1f} %)")
print(f"  t moyen {b['tmoy']:.2f}")
print(f"  -> {'DATATION RETENUE' if ok else 'insuffisant'}")
if b["qui"]:
    print(f"\n  series du Lot qui concordent :")
    for t, j in sorted(b["qui"], reverse=True)[:10]:
        print(f"    t={t:>5.2f}  {NOMS[j]:<20} ({FILES[j]})")

json.dump({"debut": int(b["debut"]), "fin": int(b["fin"]), "n": int(b["n"]),
           "retires": b["retires"], "nb": int(b["nb"]), "nser": int(b["nser"]),
           "glk": float(b["glk"]), "tmoy": float(b["tmoy"]),
           "seuil_nb": S_NB, "seuil_glk": S_GL, "retenu": bool(ok),
           "concordances": [[float(t), NOMS[j], str(FILES[j])] for t, j in b["qui"]]},
          open(os.path.join(WORK, "date_finale.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 8), sharex=True)
yr = np.arange(Y0, Y0+len(b["nbv"]))
ax[0].plot(yr, b["nbv"], lw=.8, color="#3b6ea5")
ax[0].axhline(S_NB, color="#c1443c", ls="--", label=f"hasard 95 % ({S_NB:.0f})")
ax[0].plot(b["debut"], b["nb"], "o", color="#c1443c", ms=10)
ax[0].annotate(f"{b['debut']}-{b['fin']}\n{b['nb']} concordances",
               (b["debut"], b["nb"]), textcoords="offset points", xytext=(10, 4),
               fontweight="bold")
ax[0].set_ylabel("series concordantes"); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title("Poutre 3 — datation par consensus (indexation diflog, "
                "methode validee a 62 %)", fontweight="bold")
ax[1].plot(yr, b["glv"], lw=.8, color="#4a8c5f")
ax[1].axhline(S_GL, color="#c1443c", ls="--")
ax[1].set_ylabel("Gleichlaufigkeit (%)"); ax[1].set_xlabel("annee du 1er cerne")
ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "date_finale.png"), dpi=110)
print("-> diagnostic/date_finale.png")
