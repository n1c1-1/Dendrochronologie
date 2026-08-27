"""Datation par SEGMENTS (principe de COFECHA).

Si la serie est juste, tous ses segments doivent pointer vers la MEME annee
de depart. Si un cerne est en trop (ou manquant) au rang k, les segments
situes apres k sont decales de 1 an par rapport a ceux d'avant : le desaccord
LOCALISE l'erreur au lieu de la subir.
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
MINOV = 30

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

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[0.0], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = diflog(s["vals"]); IDX[a:a+len(b), j] = b
print(f"corpus : {len(S)} series, {Y0}-{Y1}")

def profil_nb(w, tseuil=3.0):
    """nombre de series concordantes a chaque position"""
    x = diflog(w); n = len(x); nb = np.zeros(NY)
    for o in range(NY-n+1):
        seg = IDX[o:o+n]; m = np.isfinite(seg)
        good = np.flatnonzero(m.sum(axis=0) >= MINOV)
        if not len(good): continue
        c = 0
        for jj in good:
            mm = m[:, jj]; a_ = x[mm]; b_ = seg[mm, jj]
            if a_.std() < 1e-9 or b_.std() < 1e-9: continue
            r = np.clip(np.corrcoef(a_, b_)[0, 1], -.999999, .999999)
            nn = int(mm.sum()); t = r*np.sqrt(nn-2)/np.sqrt(1-r*r)
            if t >= tseuil: c += 1
        nb[o] = c
    return nb

P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
W = np.diff(pos)*10
print(f"serie : {len(W)} largeurs, moyenne {W.mean():.2f} mm")

LSEG, PAS = 40, 6
print(f"\n=== segments de {LSEG} cernes, pas de {PAS} ===")
print(f"{'segment':<12}{'annee de depart implicite':>26}{'nb':>5}{'2e':>5}")
res = []
for a in range(0, len(W)-LSEG+1, PAS):
    w = W[a:a+LSEG]
    nb = profil_nb(w)
    b = int(np.argmax(nb))
    n1 = nb[b]
    nb2 = nb.copy(); nb2[max(0, b-4):b+5] = -1
    n2 = nb2.max()
    depart = Y0 + b - a           # annee du 1er cerne de la SERIE ENTIERE
    res.append((a, depart, int(n1), int(n2)))
    print(f"cernes {a:>2}-{a+LSEG:<4}{depart:>26}{int(n1):>5}{int(n2):>5}")

dep = np.array([r[1] for r in res]); pds = np.array([r[2] for r in res])
print(f"\nannees de depart proposees : {sorted(set(dep))}")
from collections import Counter
c = Counter(dep)
print(f"accords : {c.most_common(5)}")
best_dep, nvotes = c.most_common(1)[0]
print(f"\n-> depart le plus vote : {best_dep}  ({nvotes}/{len(res)} segments)")
print(f"   fin de serie correspondante : {best_dep+len(W)}")

# regroupement a +/-2 ans (une erreur de comptage decale de 1 ou 2)
grp = {}
for d, p_ in zip(dep, pds):
    cle = None
    for k in grp:
        if abs(k-d) <= 2: cle = k; break
    if cle is None: grp[d] = [(d, p_)]
    else: grp[cle].append((d, p_))
best = max(grp.items(), key=lambda kv: (len(kv[1]), sum(p for _, p in kv[1])))
print(f"\nregroupement a +/-2 ans : le groupe le plus fort est autour de "
      f"{best[0]} avec {len(best[1])} segments "
      f"(annees {sorted(d for d, _ in best[1])})")

json.dump({"segments": [[int(a), int(d), int(n1), int(n2)] for a, d, n1, n2 in res],
           "depart_vote": int(best_dep), "votes": int(nvotes),
           "n_segments": len(res)},
          open(os.path.join(WORK, "segments.json"), "w"), indent=1)

fig, ax = plt.subplots(figsize=(15, 6))
ax.plot([r[0] for r in res], dep, "o-", ms=7, color="#3b6ea5")
ax.axhline(best_dep, color="#c1443c", ls="--",
           label=f"depart le plus vote : {best_dep}")
for a, d, n1, n2 in res:
    ax.annotate(str(n1), (a, d), textcoords="offset points", xytext=(0, 8),
                ha="center", fontsize=8)
ax.set_xlabel("position du segment dans la serie (n° de cerne)")
ax.set_ylabel("annee de depart de la serie, deduite du segment")
ax.legend(); ax.grid(alpha=.3)
ax.set_title("Datation par segments — un alignement horizontal = serie coherente",
             fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "segments.png"), dpi=110)
print("-> diagnostic/segments.png")
