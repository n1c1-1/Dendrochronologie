"""Datation par CONSENSUS sur le corpus entier — methode de reference.

On ne compare plus a une moyenne, mais a CHACUNE des 271 series du Lot.
A chaque position d'essai on compte combien de series concordent (t >= seuil)
et on mesure la Gleichlaufigkeit. Une vraie date se voit comme un PIC du
nombre de correspondances, pas comme un t isole.

Le script se valide d'abord lui-meme en leave-one-building-out.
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
rng = np.random.default_rng(77)

# ---------------------------------------------------------------- corpus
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
print(f"corpus : {len(S)} series, {Y0}-{Y1}")

def bp(v, n=5):
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

# matrices : indices BP et VARIATIONS de signe (pour la Gleichlaufigkeit)
IDX = np.full((NY, len(S)), np.nan)
SGN = np.full((NY, len(S)), np.nan)
FILES = []
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0
    v = np.asarray(s["vals"], float)
    b = bp(v); IDX[a:a+len(b), j] = b
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
    FILES.append(s["file"])
FILES = np.array(FILES)

MINOV = 50            # recouvrement minimal, en cernes
TSEUIL = 3.5          # une "concordance" individuelle

def stats(x, sx, cols=None):
    """pour chaque position, nb de concordances, t moyen, GLK moyenne"""
    n = len(x)
    use = np.arange(IDX.shape[1]) if cols is None else np.asarray(cols)
    nb = np.zeros(NY); tm = np.zeros(NY); gl = np.zeros(NY); nser = np.zeros(NY)
    xc = x - x.mean(); xs = np.sqrt((xc*xc).sum())
    for o in range(NY-n+1):
        seg = IDX[o:o+n, use]
        m = np.isfinite(seg)
        ov = m.sum(axis=0)
        ok = ov >= MINOV
        if not ok.any(): continue
        ts = []
        for jj in np.flatnonzero(ok):
            mm = m[:, jj]
            a_ = x[mm]; b_ = seg[mm, jj]
            if a_.std() < 1e-9 or b_.std() < 1e-9: continue
            r = np.clip(np.corrcoef(a_, b_)[0, 1], -0.999999, 0.999999)
            nn = int(mm.sum())
            ts.append(r*np.sqrt(nn-2)/np.sqrt(1-r*r))
        if not ts: continue
        ts = np.array(ts)
        nb[o] = (ts >= TSEUIL).sum()
        tm[o] = ts.mean()
        nser[o] = len(ts)
        # Gleichlaufigkeit sur les signes de variation
        sg = SGN[o:o+n-1, use]
        mg = np.isfinite(sg) & np.isfinite(sx[:, None])
        acc = (sg == sx[:, None]) & mg
        tot = mg.sum()
        gl[o] = 100.0*acc.sum()/tot if tot > 30 else 0.0
    return nb, tm, gl, nser

def prepare(w):
    x = bp(w)
    sx = np.sign(np.diff(np.asarray(w, float)))
    return x, sx

def analyse(w, cols=None, label=""):
    x, sx = prepare(w)
    nb, tm, gl, nser = stats(x, sx, cols)
    score = nb + 0.0
    b = int(np.argmax(score))
    return dict(pos=b, debut=Y0+b, fin=Y0+b+len(w), nb=int(nb[b]),
                tmoy=float(tm[b]), glk=float(gl[b]), nser=int(nser[b]),
                nbv=nb, glv=gl, tmv=tm)

# ---------------------------------------------------------------- validation
print(f"\n=== VALIDATION de la methode (leave-one-building-out, N=71) ===")
N = 71
ok = tot = 0
marges = []
for s in S[::4]:
    v = np.asarray(s["vals"], float)
    if len(v) < N: continue
    sub = v[-N:]; vrai = int(s["ORI"])+len(v)-N
    cols = np.flatnonzero(FILES != s["file"])
    r = analyse(sub, cols)
    tot += 1
    if r["debut"] == vrai: ok += 1
    # marge : ecart entre le meilleur pic et le 2e, hors +/-5 ans
    nbv = r["nbv"].copy(); b = r["pos"]
    nbv[max(0, b-5):b+6] = -1
    marges.append(r["nb"] - nbv.max())
print(f"  {ok}/{tot} datees correctement = {100*ok/max(tot,1):.0f} %")
print(f"  (ancienne methode, comparaison a la moyenne : 33 %)")

# seuil : que donne le hasard ?
print(f"\n=== niveau de hasard (series aleatoires de {N} cernes) ===")
sim_nb = []; sim_glk = []
for _ in range(120):
    w = np.exp(rng.normal(0, .45, N))*127
    r = analyse(w)
    sim_nb.append(r["nb"]); sim_glk.append(r["glk"])
sim_nb = np.array(sim_nb); sim_glk = np.array(sim_glk)
print(f"  nb de concordances : median {np.median(sim_nb):.0f} | "
      f"95e {np.percentile(sim_nb,95):.0f} | 99e {np.percentile(sim_nb,99):.0f} "
      f"| max {sim_nb.max():.0f}")
print(f"  GLK au pic : median {np.median(sim_glk):.0f} % | "
      f"95e {np.percentile(sim_glk,95):.0f} %")
SEUIL_NB = float(np.percentile(sim_nb, 95))
SEUIL_GLK = float(np.percentile(sim_glk, 95))

# ---------------------------------------------------------------- la poutre
P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))

def serie(retirer):
    keep = np.ones(len(pos), bool)
    for i in retirer: keep[i] = False
    return np.diff(pos[keep])*10

VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
print(f"\n=== POUTRE 3 : {len(pos)} cernes, {len(VAR)} variantes ===")
print(f"{'t moy':>7}{'nb':>5}{'GLK':>7}{'debut':>7}{'fin':>7}{'nser':>6}   retires")
RES = []
for c in VAR:
    w = serie(c)
    if len(w) < MINOV: continue
    r = analyse(w); r["retires"] = list(map(int, c)); r["n"] = len(w)+1
    RES.append(r)
RES.sort(key=lambda d: (-d["nb"], -d["tmoy"]))
for r in RES[:12]:
    print(f"{r['tmoy']:>7.2f}{r['nb']:>5}{r['glk']:>7.1f}{r['debut']:>7}"
          f"{r['fin']:>7}{r['nser']:>6}   {r['retires'] or '(aucun)'}")

b = RES[0]
print(f"\n=== MEILLEUR CALAGE ===")
print(f"  {b['debut']} - {b['fin']}  ({b['n']} cernes, {b['retires'] or 'aucun retire'})")
print(f"  {b['nb']} series concordantes sur {b['nser']} testees  "
      f"(seuil hasard 95 % : {SEUIL_NB:.0f})")
print(f"  t moyen {b['tmoy']:.2f}   GLK {b['glk']:.1f} %  "
      f"(seuil hasard 95 % : {SEUIL_GLK:.0f} %)")
verdict = ("DATE" if b["nb"] > SEUIL_NB and b["glk"] > SEUIL_GLK
           else "insuffisant")
print(f"  -> {verdict}")

json.dump({"debut": b["debut"], "fin": b["fin"], "nb": b["nb"], "nser": b["nser"],
           "tmoy": b["tmoy"], "glk": b["glk"], "retires": b["retires"],
           "seuil_nb": SEUIL_NB, "seuil_glk": SEUIL_GLK, "verdict": verdict,
           "validation_pct": 100*ok/max(tot, 1)},
          open(os.path.join(WORK, "consensus.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 8), sharex=True)
yr = np.arange(Y0, Y0+len(b["nbv"]))
ax[0].plot(yr, b["nbv"], lw=.8, color="#3b6ea5")
ax[0].axhline(SEUIL_NB, color="#c1443c", ls="--", label=f"hasard 95 % ({SEUIL_NB:.0f})")
ax[0].plot(b["debut"], b["nb"], "o", color="#c1443c", ms=9)
ax[0].set_ylabel("nb de series concordantes"); ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title(f"Poutre 3 — consensus sur {len(S)} series du Lot", fontweight="bold")
ax[1].plot(yr, b["glv"], lw=.8, color="#4a8c5f")
ax[1].axhline(SEUIL_GLK, color="#c1443c", ls="--")
ax[1].set_ylabel("Gleichlaufigkeit (%)"); ax[1].set_xlabel("annee du 1er cerne")
ax[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "consensus_poutre3.png"), dpi=110)
print("-> diagnostic/consensus_poutre3.png")
