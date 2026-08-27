# -*- coding: utf-8 -*-
"""Les datations tiennent-elles quand on bouge les reglages ?

Une date qui change avec le recouvrement minimal exige n'est pas une date.
On rejoue les deux poutres pour plusieurs valeurs de MINOV et on regarde si
le calage reste le meme. Formule d'annee corrigee : Y0+o+L-1.
"""
import os, json, glob, re, itertools
import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
TS = 3.5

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

def date_brute(w, minov):
    """calage de la serie TELLE QUE MESUREE, sans rognage ni retrait"""
    nb, ns, glm, tmx = balayage(w, minov)
    v = np.where(ns >= 5, np.maximum(nb-1., 0)*np.maximum(glm-55., 0)/10., 0)
    if v.max() <= 0: return None
    o = int(np.argmax(v))
    return dict(annee=Y0+o+len(w)-1, score=float(v[o]), nb=float(nb[o]),
                ns=float(ns[o]), glk=float(glm[o]), t=float(tmx[o]),
                second=float(np.sort(v)[-2]))

for nom, chemin in (("poutre 3 (73 cernes)",
                     os.path.join(WORK, "projets", "rayon_1.json")),
                    ("poutre 3 bis (74 cernes)",
                     os.path.join(WORK, "projets", "projet_20260822_2219.json")),
                    ("poutre 4 (35 cernes)",
                     os.path.join(WORK, "jeux", "sample04", "projets",
                                  "sample04_20260823_1302.json"))):
    P = json.load(open(chemin))
    w = np.diff(np.array(P["positions_cm"], float))*10
    print(f"\n=== {nom} : {len(w)} largeurs ===")
    print(f"{'MINOV':>7}{'annee':>8}{'score':>8}{'nb':>5}{'couv':>6}"
          f"{'GLK':>7}{'t max':>7}{'2e score':>10}")
    lim = min(len(w)-1, 60)
    grille = [m for m in (20, 25, 28, 30, 35, 40, 45, 50, 55) if m <= lim]
    annees = []
    for m in grille:
        r = date_brute(w, m)
        if r is None:
            print(f"{m:>7}       --"); continue
        annees.append(r["annee"])
        print(f"{m:>7}{r['annee']:>8}{r['score']:>8.1f}{r['nb']:>5.0f}"
              f"{r['ns']:>6.0f}{r['glk']:>7.1f}{r['t']:>7.2f}{r['second']:>10.1f}")
    if annees:
        u, c = np.unique(annees, return_counts=True)
        dom = int(u[np.argmax(c)])
        print(f"   -> annee dominante {dom} sur {c.max()}/{len(annees)} reglages"
              f"   (annees vues : {sorted(set(annees))})")
