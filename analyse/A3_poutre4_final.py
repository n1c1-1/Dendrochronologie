# -*- coding: utf-8 -*-
"""Poutre 4 : datation corrigee, et surtout FIABILITE mesuree.

Deux corrections par rapport a A1 :
  - l'annee du dernier cerne est Y0+o+L-1 (L = nombre de largeurs), calee sur
    des series du Lot dont on connait les dates ;
  - on ne se contente pas d'un p de hasard : on refait dater par la meme
    methode des morceaux de 35 cernes tires du referentiel, site d'origine
    exclu, et on compte combien tombent juste. C'est la vraie mesure de
    confiance pour une serie aussi courte.
"""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
DIAG = os.path.join(PROJ, "diagnostic"); os.makedirs(DIAG, exist_ok=True)
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
P4 = os.path.join(WORK, "jeux", "sample04", "projets",
                  "sample04_20260823_1302.json")
TS, MINOV = 3.5, 28
RNG = np.random.default_rng(1440)

def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p), "name": b.splitlines()[0].strip()}
        for k in ("ESP", "LON", "ORI", "AUB"):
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
FILES = np.array([s["file"] for s in S])
print(f"referentiel du Lot : {len(S)} series de chene, {Y0}-{Y1}")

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

def balayage(w, masque_exclu=None):
    """rend, par calage : nb de concordances, nb de series couvrantes,
    GLK moyenne des concordantes, t max. L'annee du DERNIER cerne du
    calage o est Y0+o+len(w)-1."""
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY); ns = np.zeros(NY); glm = np.zeros(NY); tmx = np.zeros(NY)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        if masque_exclu is not None: M = M & ~masque_exclu[None, :]
        cnt = M.sum(axis=0).astype(float); good = cnt >= MINOV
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
        if masque_exclu is not None: G = G & ~masque_exclu[None, :]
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

def vraisemblance(w, masque_exclu=None):
    nb, ns, glm, tmx = balayage(w, masque_exclu)
    v = np.where(ns >= 5, np.maximum(nb-1., 0)*np.maximum(glm-55., 0)/10., 0)
    return v, nb, ns, glm, tmx

def annee_fin(o, L): return Y0+o+L-1

# ================================================================
#  1. FIABILITE : on date des morceaux de 35 cernes du referentiel
# ================================================================
print(f"\n[1] fiabilite de la methode sur 35 cernes (site d'origine exclu)")
cands = [(j, s) for j, s in enumerate(S) if len(s["vals"]) >= 60]
RNG.shuffle(cands)
just = 0; total = 0; ecarts = []; tbons = []; tmauvais = []
for j, s in cands:
    if total >= 60: break
    vals = np.asarray(s["vals"], float); ori = int(s["ORI"])
    k0 = int(RNG.integers(0, len(vals)-35))
    w = vals[k0:k0+35]
    vrai = ori+k0+34
    excl = (FILES == s["file"])            # tout le site est retire
    v, nb, ns, glm, tmx = vraisemblance(w, excl)
    if v.max() <= 0: continue
    o = int(np.argmax(v)); a = annee_fin(o, len(w))
    total += 1; ecarts.append(a-vrai)
    if abs(a-vrai) <= 1:
        just += 1; tbons.append(tmx[o])
    else:
        tmauvais.append(tmx[o])
ecarts = np.array(ecarts)
print(f"   {total} morceaux dates, {just} justes a +/-1 an "
      f"-> {100*just/max(total,1):.0f} % de reussite")
print(f"   t max des datations justes   : mediane "
      f"{np.median(tbons) if tbons else float('nan'):.2f}")
print(f"   t max des datations fausses  : mediane "
      f"{np.median(tmauvais) if tmauvais else float('nan'):.2f}")
print(f"   -> un t eleve ne distingue donc PAS le vrai du faux a cette longueur"
      if tbons and tmauvais and abs(np.median(tbons)-np.median(tmauvais)) < 0.8
      else "   -> le t separe un peu le vrai du faux")

# pour comparaison : la meme chose avec 73 cernes (longueur de la poutre 3)
print(f"\n    memoire : la meme mesure sur 73 cernes")
just73 = 0; tot73 = 0
for j, s in cands:
    if tot73 >= 40: break
    vals = np.asarray(s["vals"], float); ori = int(s["ORI"])
    if len(vals) < 80: continue
    k0 = int(RNG.integers(0, len(vals)-74))
    w = vals[k0:k0+74]; vrai = ori+k0+73
    v, nb, ns, glm, tmx = vraisemblance(w, FILES == s["file"])
    if v.max() <= 0: continue
    o = int(np.argmax(v)); tot73 += 1
    if abs(annee_fin(o, len(w))-vrai) <= 1: just73 += 1
print(f"    {tot73} morceaux, {just73} justes -> {100*just73/max(tot73,1):.0f} %")

# ================================================================
#  2. DATATION DE LA POUTRE 4
# ================================================================
P = json.load(open(P4))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
W = np.diff(pos)*10
print(f"\n[2] poutre 4 : {len(pos)} cernes, {len(W)} largeurs, "
      f"moyenne {W.mean():.2f} mm")

def serie(ret, d0, d1):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    p = pos[keep]; p = p[d0:len(p)-d1] if d1 else p[d0:]
    return np.diff(p)*10

VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
POIDS = np.zeros(NY+200); detail = {}
for c in VAR:
    for d0 in (0, 2, 4):
        for d1 in (0, 2):
            w = serie(c, d0, d1)
            if len(w) < MINOV+1: continue
            v, nb, ns, glm, tmx = vraisemblance(w)
            if v.max() <= 0: continue
            vn = v/v.sum()
            for o in np.flatnonzero(vn > 0):
                fin = annee_fin(o, len(w))+d1     # d1 cernes rognes au bord
                if 0 <= fin-Y0 < len(POIDS):
                    POIDS[fin-Y0] += vn[o]
                    detail.setdefault(int(fin), []).append(
                        (float(nb[o]), float(glm[o]), float(tmx[o])))
POIDS /= POIDS.sum()
ans = np.arange(Y0, Y0+len(POIDS))
LISSE = uniform_filter1d(POIDS, 5); LISSE /= LISSE.sum()
top = np.argsort(LISSE)[::-1]
print(f"\n   {'rang':>5}{'annee':>7}{'proba':>9}{'nb':>5}{'GLK':>7}{'t max':>7}")
vus = []
for i in top:
    a = int(ans[i])
    if any(abs(a-v) <= 6 for v in vus): continue
    vus.append(a); d = detail.get(a, [])
    print(f"   {len(vus):>5}{a:>7}{100*LISSE[i]:>8.1f}%"
          f"{max((x[0] for x in d), default=0):>5.0f}"
          f"{max((x[1] for x in d), default=0):>7.1f}"
          f"{max((x[2] for x in d), default=0):>7.2f}")
    if len(vus) >= 5: break
best_an = int(ans[top[0]])

# statistiques exactes a ce calage, serie complete
v, nb, ns, glm, tmx = vraisemblance(W)
o_b = int(np.flatnonzero(annee_fin(np.arange(NY), len(W)) == best_an)[0])
print(f"\n   au calage retenu ({best_an}) : {ns[o_b]:.0f} series couvrantes, "
      f"{nb[o_b]:.0f} concordantes, GLK {glm[o_b]:.1f} %, t max {tmx[o_b]:.2f}")

# ================================================================
#  3. LES DEUX POUTRES SE RENCONTRENT-ELLES ?
# ================================================================
P3 = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
W3 = np.diff(np.array(P3["positions_cm"], float))*10
v3, nb3, ns3, glm3, tmx3 = vraisemblance(W3)
o3 = int(np.argmax(v3)); an3 = annee_fin(o3, len(W3))
print(f"\n[3] poutre 3 recalculee avec la formule corrigee : "
      f"dernier cerne {an3} ({nb3[o3]:.0f} concordances, GLK {glm3[o3]:.1f} %)")
print(f"    poutre 4 : {best_an}   ->  ecart de {abs(best_an-an3)} an(s)")

res = {"poutre4_dernier_cerne": best_an, "poutre4_premier_cerne": best_an-len(pos)+1,
       "poutre3_dernier_cerne": int(an3),
       "fiabilite_35_cernes": round(100*just/max(total, 1)),
       "fiabilite_73_cernes": round(100*just73/max(tot73, 1)),
       "n_couvrantes": float(ns[o_b]), "n_concordantes": float(nb[o_b]),
       "glk": float(glm[o_b]), "t_max": float(tmx[o_b]),
       "abattage_min": best_an+4, "abattage_max": best_an+34,
       "abattage_probable": best_an+15}
json.dump(res, open(os.path.join(WORK, "poutre4_final.json"), "w"), indent=1)
print(f"\n=== POUTRE 4 ===")
print(f"   serie {best_an-len(pos)+1} - {best_an}  ({len(pos)} cernes)")
print(f"   abattage entre {best_an+4} et {best_an+34}, plus probable vers {best_an+15}")
print(f"   fiabilite mesuree de la methode a 35 cernes : "
      f"{100*just/max(total,1):.0f} %")

fig, ax = plt.subplots(2, 1, figsize=(15, 7.5),
                       gridspec_kw={"height_ratios": [2, 1]})
m = (ans >= 1000) & (ans <= 1900)
ax[0].fill_between(ans[m], 0, 100*LISSE[m], color="#3b6ea5", alpha=.85)
ax[0].axvline(best_an, color="#c1443c", lw=2)
ax[0].axvline(an3, color="#2e7d32", lw=1.6, ls="--")
ax[0].annotate(f"poutre 4 : {best_an}", (best_an, 100*LISSE[top[0]]),
               color="#c1443c", fontweight="bold", xytext=(6, 0),
               textcoords="offset points")
ax[0].annotate(f"poutre 3 : {an3}", (an3, 100*LISSE[top[0]]*0.7),
               color="#2e7d32", fontweight="bold", xytext=(6, 0),
               textcoords="offset points")
ax[0].set_ylabel("probabilite (%)"); ax[0].grid(alpha=.3)
ax[0].set_title("Poutre 4 — annee du dernier cerne mesure", fontweight="bold")
ax[1].hist(ecarts, bins=np.arange(-60, 61, 2), color="#9d907c")
ax[1].axvline(0, color="#c1443c", lw=2)
ax[1].set_xlabel("erreur de datation (ans) sur des series connues de 35 cernes")
ax[1].set_title(f"Fiabilite mesuree : {just}/{total} justes a +/-1 an", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre4_final.png"), dpi=115)
print("-> diagnostic/poutre4_final.png")
