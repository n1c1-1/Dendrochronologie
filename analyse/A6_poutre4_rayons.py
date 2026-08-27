# -*- coding: utf-8 -*-
"""Poutre 4 : trois rayons.

1. Les rayons s'accordent-ils entre eux ? C'est le controle du comptage :
   trois lectures independantes du meme arbre doivent donner la meme suite
   de bonnes et de mauvaises annees.
2. Serie moyenne, puis datation - de chaque rayon seul et de la moyenne.
3. Stabilite selon le recouvrement minimal exige.

Formule d'annee : Y0+o+L-1 (calee sur des series du Lot datees).
"""
import os, json, glob, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
DIAG = os.path.join(PROJ, "diagnostic"); os.makedirs(DIAG, exist_ok=True)
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
PJ = os.path.join(WORK, "jeux", "sample04", "projets")
TS = 3.5
RNG = np.random.default_rng(43)

# ------------------------------------------------------------- referentiel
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
Y0 = min(int(s["ORI"]) for s in S)
Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S); NY = Y1-Y0+1
print(f"referentiel du Lot : {len(S)} series, {Y0}-{Y1}")

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan); SGN = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    IDX[a:a+len(v), j] = diflog(v)
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
MSK = np.isfinite(IDX); IDX0 = np.nan_to_num(IDX)
MSG = np.isfinite(SGN); SGN0 = np.nan_to_num(SGN)

def balayage(w, minov):
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY); ns = np.zeros(NY); glm = np.zeros(NY); tmx = np.zeros(NY)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        cnt = M.sum(axis=0).astype(float); good = cnt >= minov
        if good.sum() < 3: continue
        Y = IDX0[o:o+n]*M; Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
        num = cnt*sxy-sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)
                      * np.maximum(cnt*syy-sy_**2, 1e-12))
        r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
        G = MSG[o:o+m1]
        eg = (SGN0[o:o+m1] == sx[:, None])
        tie = (SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*G
        tot = G.sum(axis=0)
        glk = np.where(tot > 20, 100.0*acc.sum(axis=0)/np.maximum(tot, 1), 50.0)
        hit = good & (t >= TS)
        nb[o] = hit.sum(); ns[o] = good.sum()
        tmx[o] = t[good].max() if good.any() else 0
        glm[o] = glk[hit].mean() if hit.any() else glk[good].mean()
    return nb, ns, glm, tmx

def dater(w, minov):
    nb, ns, glm, tmx = balayage(w, minov)
    v = np.where(ns >= 5, np.maximum(nb-1., 0)*np.maximum(glm-55., 0)/10., 0)
    if v.max() <= 0: return None
    o = int(np.argmax(v)); sv = np.sort(v)
    return dict(an=Y0+o+len(w)-1, score=float(v[o]), nb=float(nb[o]),
                ns=float(ns[o]), glk=float(glm[o]), t=float(tmx[o]),
                marge=float(v[o]-sv[-2]) if len(sv) > 1 else 0.0)

# --------------------------------------------------------------- les rayons
R = []
for f in sorted(glob.glob(os.path.join(PJ, "*.json"))):
    d = json.load(open(f))
    p = np.array(d["positions_cm"], float)
    R.append({"nom": d["nom"][-4:], "pos": p, "w": np.diff(p)*10,
              "fin": d["fin_bois_cm"],
              "dou": np.array(d.get("douteux", [False]*len(p)), bool)})
print(f"\n{len(R)} rayons :")
for r in R:
    print(f"   {r['nom']} : {len(r['pos'])} cernes, {len(r['w'])} largeurs, "
          f"moyenne {r['w'].mean():.2f} mm, bois jusqu'a {r['fin']:.2f} cm, "
          f"{int(r['dou'].sum())} douteux")

# ------------------------------------------- 1. accord entre rayons
print(f"\n[1] accord entre rayons (indices diflog, decalage libre)")
def accord(a, b):
    xa, xb = diflog(a), diflog(b)
    best = (-9, 0, 0)
    for lag in range(-8, 9):
        i0, j0 = max(0, lag), max(0, -lag)
        n = min(len(xa)-i0, len(xb)-j0)
        if n < 20: continue
        u, v = xa[i0:i0+n], xb[j0:j0+n]
        m = np.isfinite(u) & np.isfinite(v)
        if m.sum() < 20: continue
        rr = float(np.corrcoef(u[m], v[m])[0, 1])
        if rr > best[0]: best = (rr, lag, int(m.sum()))
    return best
print(f"   {'paire':<12}{'r':>8}{'decalage':>10}{'n':>5}   hasard a 5 %")
paires = []
for i in range(len(R)):
    for j in range(i+1, len(R)):
        rr, lag, n = accord(R[i]["w"], R[j]["w"])
        seuil = 1.96/np.sqrt(max(n-3, 1))          # r significatif a 5 %
        paires.append((R[i]["nom"], R[j]["nom"], rr, lag, n))
        print(f"   {R[i]['nom']}-{R[j]['nom']:<7}{rr:>8.3f}{lag:>10}{n:>5}"
              f"      r > {seuil:.2f}"
              f"   {'OUI' if rr > seuil else 'non'}")

# ------------------------------------------- 2. serie moyenne
print(f"\n[2] serie moyenne des trois rayons")
# on cale tout sur le rayon le plus long, au decalage trouve
base = int(np.argmax([len(r["w"]) for r in R]))
L = len(R[base]["w"])
acc = np.zeros(L); cnt = np.zeros(L)
gm = np.exp(np.mean([np.log(r["w"]).mean() for r in R]))
for k, r in enumerate(R):
    w = r["w"]*(gm/np.exp(np.log(r["w"]).mean()))   # meme niveau moyen
    # accord(a, b) rend le decalage tel que indice_dans_a = indice_dans_b + lag
    lag = 0 if k == base else accord(R[base]["w"], r["w"])[1]
    for i in range(len(w)):
        p = i+lag
        if 0 <= p < L: acc[p] += w[i]; cnt[p] += 1
M = acc/np.maximum(cnt, 1)
M = M[cnt > 0]
print(f"   {len(M)} largeurs, moyenne {M.mean():.2f} mm, "
      f"{int((cnt > 1).sum())} positions confirmees par 2 rayons ou plus")

# ------------------------------------------- 3. datation
print(f"\n[3] datation, par rayon puis en moyenne")
print(f"   {'serie':<14}{'n':>4}{'MINOV':>7}{'annee':>8}{'score':>8}{'nb':>4}"
      f"{'GLK':>7}{'t':>7}{'marge':>8}")
series = [(r["nom"], r["w"]) for r in R]+[("MOYENNE", M)]
resultats = {}
for nom, w in series:
    lim = min(len(w)-1, 45)
    annees = []
    for m in [x for x in (20, 25, 28, 30, 35, 40) if x <= lim]:
        d = dater(w, m)
        if d is None:
            print(f"   {nom:<14}{len(w):>4}{m:>7}      --"); continue
        annees.append(d["an"])
        print(f"   {nom:<14}{len(w):>4}{m:>7}{d['an']:>8}{d['score']:>8.1f}"
              f"{d['nb']:>4.0f}{d['glk']:>7.1f}{d['t']:>7.2f}{d['marge']:>8.1f}")
    if annees:
        u, c = np.unique(annees, return_counts=True)
        resultats[nom] = (int(u[np.argmax(c)]), int(c.max()), len(annees))
        print(f"   {'':14}-> {u[np.argmax(c)]} sur {c.max()}/{len(annees)} "
              f"reglages   {sorted(set(annees))}")

# ------------------------------------------- 4. test de hasard sur la moyenne
print(f"\n[4] test de hasard sur la serie moyenne (400 substitutions)")
d0 = dater(M, 28)
x = diflog(M); x = x[np.isfinite(x)]
F = np.fft.rfft(x-x.mean()); amp = np.abs(F)
sc = []; an = []
for k in range(400):
    ph = RNG.uniform(0, 2*np.pi, len(F)); ph[0] = 0
    y = np.fft.irfft(amp*np.exp(1j*ph), n=len(x))
    lw = np.concatenate([[np.log(M[0])], np.log(M[0])+np.cumsum(y)])
    ws = np.clip(np.exp(lw-lw.mean()+np.log(M).mean()), 0.2, 20.0)
    d = dater(ws, 28)
    if d: sc.append(d["score"]); an.append(d["an"])
sc = np.array(sc); an = np.array(an)
p_sc = float((sc >= d0["score"]).mean())
p_an = float((np.abs(an-d0["an"]) <= 2).mean())
print(f"   serie moyenne : {d0['an']}, score {d0['score']:.1f}, "
      f"{d0['nb']:.0f} concordances, GLK {d0['glk']:.1f} %, t {d0['t']:.2f}")
print(f"   score atteint par hasard : {100*p_sc:.1f} % des substitutions")
print(f"   annee a +/-2 ans atteinte par hasard : {100*p_an:.1f} %")

json.dump({"rayons": [{"nom": r["nom"], "n": len(r["pos"]),
                       "moy_mm": float(r["w"].mean())} for r in R],
           "accords": [{"a": a, "b": b, "r": rr, "lag": lg, "n": n}
                       for a, b, rr, lg, n in paires],
           "datations": {k: {"annee": v[0], "reglages": f"{v[1]}/{v[2]}"}
                         for k, v in resultats.items()},
           "moyenne": {"annee": d0["an"], "score": d0["score"], "nb": d0["nb"],
                       "glk": d0["glk"], "t": d0["t"],
                       "p_score": p_sc, "p_annee": p_an}},
          open(os.path.join(WORK, "poutre4_trois_rayons.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(15, 8))
for r in R:
    ax[0].plot(np.arange(1, len(r["w"])+1), r["w"], lw=1.2, marker="o", ms=3,
               label=f"rayon {r['nom']} ({len(r['pos'])} cernes)")
ax[0].plot(np.arange(1, len(M)+1), M, lw=2.4, color="k", label="moyenne")
ax[0].set_xlabel("cerne depuis la moelle"); ax[0].set_ylabel("largeur (mm)")
ax[0].legend(); ax[0].grid(alpha=.3)
ax[0].set_title("Poutre 4 — les trois rayons mesures", fontweight="bold")
ax[1].hist(an, bins=60, color="#9d907c")
ax[1].axvline(d0["an"], color="#c1443c", lw=2, label=f"serie moyenne = {d0['an']}")
ax[1].set_xlabel("annee trouvee au hasard"); ax[1].legend()
ax[1].set_title(f"Hasard : {100*p_an:.1f} % a +/-2 ans du resultat", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre4_rayons.png"), dpi=115)
print("\n-> diagnostic/poutre4_rayons.png")
