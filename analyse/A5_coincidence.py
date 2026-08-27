# -*- coding: utf-8 -*-
"""Deux poutres de deux corps de batiment differents tombent sur 1439.
Quelle est la probabilite que ce soit un hasard ?

On fabrique des series de substitution de la poutre 4 : meme spectre, donc
meme "allure" de croissance, mais aucun calage vrai possible. On les date
par la meme methode et on regarde ou elles tombent.
"""
import os, json, glob, re
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
TS, MINOV, CIBLE = 3.5, 28, 1439
RNG = np.random.default_rng(1439)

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

def date_brute(w):
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY); ns = np.zeros(NY); glm = np.zeros(NY); tmx = np.zeros(NY)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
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
        eg = (SGN0[o:o+m1] == sx[:, None])
        tie = (SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*G
        tot = G.sum(axis=0)
        glk = np.where(tot > 20, 100.0*acc.sum(axis=0)/np.maximum(tot, 1), 50.0)
        hit = good & (t >= TS)
        nb[o] = hit.sum(); ns[o] = good.sum()
        tmx[o] = t[good].max() if good.any() else 0
        glm[o] = glk[hit].mean() if hit.any() else glk[good].mean()
    v = np.where(ns >= 5, np.maximum(nb-1., 0)*np.maximum(glm-55., 0)/10., 0)
    if v.max() <= 0: return None
    o = int(np.argmax(v))
    return Y0+o+len(w)-1, float(v[o]), float(nb[o]), float(glm[o]), float(tmx[o])

P = json.load(open(os.path.join(WORK, "jeux", "sample04", "projets",
                                "sample04_20260823_1302.json")))
pos = np.array(P["positions_cm"], float); W = np.diff(pos)*10
obs = date_brute(W)
print(f"poutre 4 : {len(pos)} cernes -> dernier cerne {obs[0]}, "
      f"score {obs[1]:.1f}, {obs[2]:.0f} concordances, GLK {obs[3]:.1f} %, "
      f"t max {obs[4]:.2f}")

print(f"\n500 series de substitution (meme spectre, calage detruit)...")
x = diflog(W); x = x[np.isfinite(x)]
F = np.fft.rfft(x-x.mean()); amp = np.abs(F)
annees = []; scores = []
for k in range(500):
    ph = RNG.uniform(0, 2*np.pi, len(F)); ph[0] = 0
    y = np.fft.irfft(amp*np.exp(1j*ph), n=len(x))
    lw = np.concatenate([[np.log(W[0])], np.log(W[0])+np.cumsum(y)])
    ws = np.clip(np.exp(lw-lw.mean()+np.log(W).mean()), 0.2, 20.0)
    r = date_brute(ws)
    if r: annees.append(r[0]); scores.append(r[1])
annees = np.array(annees); scores = np.array(scores)

p_score = float((scores >= obs[1]).mean())
p_annee = float((np.abs(annees-CIBLE) <= 2).mean())
uni = 5.0/(NY-len(W))
print(f"   {len(annees)} substitutions datees")
print(f"   score aussi bon que le reel : {100*p_score:.1f} % des cas")
print(f"   tombant a +/-2 ans de {CIBLE} : {100*p_annee:.1f} % "
      f"(hasard uniforme : {100*uni:.1f} %)")
print(f"   -> la rencontre des deux poutres sur {CIBLE} a environ "
      f"1 chance sur {1/max(p_annee, 1e-9):.0f} d'etre fortuite")

json.dump({"annee": int(obs[0]), "score": obs[1], "nb": obs[2], "glk": obs[3],
           "t_max": obs[4], "p_score": p_score, "p_coincidence": p_annee,
           "hasard_uniforme": uni},
          open(os.path.join(WORK, "poutre4_coincidence.json"), "w"), indent=1)

fig, ax = plt.subplots(1, 2, figsize=(14, 4.2))
ax[0].hist(scores, bins=40, color="#9d907c")
ax[0].axvline(obs[1], color="#c1443c", lw=2, label=f"reel = {obs[1]:.1f}")
ax[0].set_xlabel("score du meilleur calage"); ax[0].legend()
ax[0].set_title(f"Le calage est-il meilleur que le hasard ? p = {p_score:.3f}",
                fontsize=10, fontweight="bold")
ax[1].hist(annees, bins=60, color="#9d907c")
ax[1].axvline(CIBLE, color="#c1443c", lw=2, label=f"poutre 3 = {CIBLE}")
ax[1].set_xlabel("annee trouvee au hasard"); ax[1].legend()
ax[1].set_title(f"Ou tombe le hasard ? {100*p_annee:.1f} % a +/-2 ans",
                fontsize=10, fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre4_coincidence.png"),
                                dpi=115)
print("-> diagnostic/poutre4_coincidence.png")
