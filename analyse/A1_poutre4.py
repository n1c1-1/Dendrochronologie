# -*- coding: utf-8 -*-
"""Datation de la poutre 4 (sample04, autre corps de batiment).

Meme methode que pour la poutre 3 : indices diflog, t de Baillie-Pilcher,
Gleichlaufigkeit, comptage des concordances sur le referentiel du Lot.
La serie n'ayant que 34 largeurs, on y ajoute un TEST DE HASARD : on rejoue
le balayage sur des series de substitution qui ont le meme spectre mais un
calage aleatoire. Si le meilleur score reel ne sort pas de ce bruit, la date
n'a pas de valeur, et il faut le dire.
"""
"""[PERIME] Conclusions remplacees par A3_poutre4_final.py,
A4_stabilite.py et A6_poutre4_rayons.py. Conserve pour la trace du
raisonnement ; la formule d'annee y a ete corrigee apres coup.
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
PROJET = os.path.join(WORK, "jeux", "sample04", "projets",
                      "sample04_20260823_1302.json")
TS = 3.5
RNG = np.random.default_rng(20260823)

# ------------------------------------------------------------------ corpus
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
Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1
print(f"referentiel du Lot : {len(S)} series de chene, {Y0}-{Y1}")

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan); SGN = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    b = diflog(v); IDX[a:a+len(b), j] = b
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
MSK = np.isfinite(IDX); IDX0 = np.nan_to_num(IDX)
MSG = np.isfinite(SGN); SGN0 = np.nan_to_num(SGN)
PROF = MSK.sum(axis=1)                      # nombre de series par annee

# ------------------------------------------------------------------ balayage
def balayage(w, minov):
    """pour chaque calage possible : concordances, GLK, t max"""
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY); ns = np.zeros(NY); glm = np.zeros(NY); tmx = np.zeros(NY)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        cnt = M.sum(axis=0).astype(float)
        good = cnt >= minov
        if good.sum() < 3: continue
        Y = IDX0[o:o+n]*M; Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
        num = cnt*sxy - sx_*sy_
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

def score(nb, ns, glm):
    """meme vraisemblance que pour la poutre 3"""
    ok = ns >= 5
    return np.where(ok, np.maximum(nb-1.0, 0)*np.maximum(glm-55.0, 0)/10.0, 0)

# ------------------------------------------------------------------ la poutre
P = json.load(open(PROJET))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
W0 = np.diff(pos)*10
print(f"\npoutre 4 : {len(pos)} cernes mesures, {len(W0)} largeurs, "
      f"{len(idx_d)} douteux (indices {idx_d})")
print(f"   largeurs : moyenne {W0.mean():.2f} mm, mediane {np.median(W0):.2f}, "
      f"de {W0.min():.2f} a {W0.max():.2f}")
print(f"   bois mesure jusqu'a {pos[-1]:.2f} cm, bois present "
      f"jusqu'a {P['fin_bois_cm']:.2f} cm "
      f"(soit {10*(P['fin_bois_cm']-pos[-1]):.1f} mm au-dela du dernier cerne)")

def serie(ret, d0, d1):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    p = pos[keep]; p = p[d0:len(p)-d1] if d1 else p[d0:]
    return np.diff(p)*10

VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
MINOV = 28
print(f"\nbalayage : recouvrement minimal {MINOV} ans, seuil t >= {TS}")

POIDS = np.zeros(NY+200); detail = {}; n_analyses = 0
BEST = None
for c in VAR:
    for d0 in (0, 2, 4):
        for d1 in (0, 2):
            w = serie(c, d0, d1)
            if len(w) < MINOV+1: continue
            nb, ns, glm, tmx = balayage(w, MINOV)
            v = score(nb, ns, glm)
            if v.max() <= 0: continue
            n_analyses += 1
            o_ = int(np.argmax(v))
            if BEST is None or v[o_] > BEST[0]:
                BEST = (float(v[o_]), o_, len(w), d1, list(c), d0,
                        float(nb[o_]), float(glm[o_]), float(tmx[o_]))
            v = v/v.sum()
            for o in np.flatnonzero(v > 0):
                fin = Y0+o+len(w)-1+d1
                if 0 <= fin-Y0 < len(POIDS):
                    POIDS[fin-Y0] += v[o]
                    detail.setdefault(fin, []).append(
                        (float(nb[o]), float(glm[o]), float(tmx[o])))
print(f"   {n_analyses} analyses agregees")

POIDS = POIDS/POIDS.sum()
ans = np.arange(Y0, Y0+len(POIDS))
LISSE = uniform_filter1d(POIDS, 5); LISSE = LISSE/LISSE.sum()
top = np.argsort(LISSE)[::-1]

print(f"\n=== annees les plus probables pour le DERNIER CERNE MESURE ===")
print(f"{'rang':>5}{'annee':>7}{'proba':>9}{'nb max':>8}{'GLK max':>9}{'t max':>7}")
vus = []
for i in top:
    a = int(ans[i])
    if any(abs(a-v) <= 6 for v in vus): continue
    vus.append(a); d = detail.get(a, [])
    print(f"{len(vus):>5}{a:>7}{100*LISSE[i]:>8.1f}%"
          f"{max((x[0] for x in d), default=0):>8.0f}"
          f"{max((x[1] for x in d), default=0):>9.1f}"
          f"{max((x[2] for x in d), default=0):>7.2f}")
    if len(vus) >= 6: break

best_an = int(ans[top[0]])
masse = float(LISSE[max(0, top[0]-10):top[0]+11].sum())

# ------------------------------------------------------- test de hasard
# series de substitution : meme spectre (donc meme autocorrelation) mais
# phases aleatoires -> aucun calage vrai ne peut subsister
print(f"\ntest de hasard : 300 series de substitution...")
x0r = diflog(W0); x0r = x0r[np.isfinite(x0r)]
F = np.fft.rfft(x0r-x0r.mean()); amp = np.abs(F)
nulls = []
for k in range(300):
    ph = RNG.uniform(0, 2*np.pi, len(F)); ph[0] = 0
    y = np.fft.irfft(amp*np.exp(1j*ph), n=len(x0r))
    # on repasse en largeurs positives, meme moyenne et meme dispersion
    lw = np.concatenate([[np.log(W0[0])], np.log(W0[0])+np.cumsum(y)])
    ws = np.exp(lw-lw.mean()+np.log(W0).mean())
    ws = np.clip(ws, 0.2, 20.0)
    nb, ns, glm, tmx = balayage(ws, MINOV)
    v = score(nb, ns, glm)
    nulls.append(float(v.max()))
nulls = np.array(nulls)
obs = BEST[0]
p = float((nulls >= obs).mean())
print(f"   meilleur score reel      : {obs:.2f}")
print(f"   hasard : mediane {np.median(nulls):.2f}, "
      f"90e centile {np.percentile(nulls, 90):.2f}, max {nulls.max():.2f}")
print(f"   p = {p:.3f}  ({int((nulls >= obs).sum())}/300 tirages font aussi bien)")

# --------------------------------------------- comparaison avec la poutre 3
print("\ncomparaison directe avec la poutre 3 (meme batisse) :")
try:
    P3 = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
    w3 = np.diff(np.array(P3["positions_cm"], float))*10
    a4 = diflog(W0); a3 = diflog(w3)
    best3 = (-9, 0)
    for lag in range(-(len(w3)-20), len(w3)-20):
        i0 = max(0, lag); j0 = max(0, -lag)
        n_ = min(len(a4)-j0, len(a3)-i0)
        if n_ < 25: continue
        u, v_ = a4[j0:j0+n_], a3[i0:i0+n_]
        m = np.isfinite(u) & np.isfinite(v_)
        if m.sum() < 25: continue
        r = float(np.corrcoef(u[m], v_[m])[0, 1])
        t = r*np.sqrt(m.sum()-2)/np.sqrt(max(1e-9, 1-r*r))
        if t > best3[0]: best3 = (t, lag)
    print(f"   meilleur t entre les deux poutres : {best3[0]:.2f} "
          f"(decalage {best3[1]} cernes)  -> {'exploitable' if best3[0] >= 3.5 else 'non concluant'}")
except Exception as e:
    print("   comparaison impossible :", e)

# ------------------------------------------------------------------ sortie
n_mes = len(pos)
res = {"cernes": int(n_mes), "largeurs": int(len(W0)),
       "largeur_moyenne_mm": float(W0.mean()),
       "annee_dernier_cerne": best_an, "masse_pm10": masse,
       "top": [int(a) for a in vus],
       "prob": [float(LISSE[np.where(ans == a)[0][0]]) for a in vus],
       "score_observe": obs, "p_hasard": p,
       "nb_concordances": BEST[6], "glk": BEST[7], "t_max": BEST[8],
       "abattage_min": best_an+4, "abattage_max": best_an+34,
       "abattage_probable": best_an+15}
json.dump(res, open(os.path.join(WORK, "poutre4_datation.json"), "w"), indent=1)

print(f"\n=== HYPOTHESE LA PLUS PROBABLE (poutre 4) ===")
print(f"   dernier cerne mesure : {best_an}   (+/-10 ans : {100*masse:.0f} % de la masse)")
print(f"   premier cerne vers     {best_an-n_mes+1}")
print(f"   {BEST[6]:.0f} series concordantes, GLK {BEST[7]:.1f} %, t max {BEST[8]:.2f}")
print(f"   abattage entre {best_an+4} et {best_an+34}, le plus probable vers {best_an+15}")

fig, ax = plt.subplots(2, 1, figsize=(15, 7.5),
                       gridspec_kw={"height_ratios": [2, 1]})
m = (ans >= 1000) & (ans <= 1900)
ax[0].fill_between(ans[m], 0, 100*LISSE[m], color="#3b6ea5", alpha=.85)
ax[0].axvline(best_an, color="#c1443c", lw=2)
ax[0].annotate(f"{best_an}", (best_an, 100*LISSE[top[0]]), color="#c1443c",
               fontweight="bold", fontsize=13, xytext=(6, 2),
               textcoords="offset points")
ax[0].set_ylabel("probabilite (%)"); ax[0].grid(alpha=.3)
ax[0].set_title("Poutre 4 (sample04) — vraisemblance du dernier cerne mesure",
                fontweight="bold")
ax[1].hist(nulls, bins=40, color="#9d907c", label="hasard (300 tirages)")
ax[1].axvline(obs, color="#c1443c", lw=2, label=f"observe = {obs:.1f}")
ax[1].set_xlabel("meilleur score de calage"); ax[1].legend()
ax[1].set_title(f"Test de hasard : p = {p:.3f}", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre4.png"), dpi=115)
print("-> diagnostic/poutre4.png")
