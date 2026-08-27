# -*- coding: utf-8 -*-
"""Poutre 4 : verifications de l'hypothese 1440.

Trois questions, dans l'ordre ou elles peuvent tuer le resultat :
  1. le referentiel du Lot est-il simplement plus fourni vers 1440 ?
     (biais de profondeur -> test binomial)
  2. la concordance avec la poutre 3 (1439) est-elle une coincidence ?
     (on regarde ou tombent les series de substitution)
  3. quelles series concordent, et de quels sites ?
"""
"""[PERIME] Conclusions remplacees par A3_poutre4_final.py,
A4_stabilite.py et A6_poutre4_rayons.py. Conserve pour la trace du
raisonnement ; la formule d'annee y a ete corrigee apres coup.
"""

import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
PROJET = os.path.join(WORK, "jeux", "sample04", "projets",
                      "sample04_20260823_1302.json")
TS, MINOV = 3.5, 28
AN_P3 = 1439                       # dernier cerne mesure retenu pour la poutre 3
RNG = np.random.default_rng(4041)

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

def scan(w):
    """rend t et GLK pour chaque calage x chaque serie de reference"""
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    T = np.full((NY, len(S)), np.nan); GL = np.full((NY, len(S)), np.nan)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        cnt = M.sum(axis=0).astype(float); good = cnt >= MINOV
        if not good.any(): continue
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
        T[o] = np.where(good, t, np.nan); GL[o] = np.where(good, glk, np.nan)
    return T, GL

P = json.load(open(PROJET))
pos = np.array(P["positions_cm"], float); W = np.diff(pos)*10
n = len(W)+1
T, GL = scan(W)
NB = np.nansum(T >= TS, axis=1)
NS = np.isfinite(T).sum(axis=1)
FIN = Y0+np.arange(NY)+len(W)-1          # annee du dernier cerne pour ce calage

o_best = int(np.flatnonzero(FIN == 1440)[0])
print(f"poutre 4 : {n} cernes, {len(W)} largeurs")
print(f"\n--- calage retenu : dernier cerne = {FIN[o_best]} "
      f"(serie {FIN[o_best]-n+1} - {FIN[o_best]}) ---")
print(f"   {NS[o_best]} series du Lot couvrent cette fenetre")
print(f"   {NB[o_best]} concordent a t >= {TS}")

# ---------------------------------------------------------- 1. biais de depth
print("\n[1] le referentiel est-il plus fourni vers 1440 ?")
ok = NS >= 5
print(f"   series couvrantes : mediane {np.median(NS[ok]):.0f}, "
      f"maxi {NS[ok].max():.0f} (atteint en {int(FIN[ok][np.argmax(NS[ok])])})")
print(f"   a notre calage : {NS[o_best]:.0f} series "
      f"-> {100*(NS[ok] < NS[o_best]).mean():.0f}e centile de la profondeur")
# taux de fausse concordance, mesure sur TOUT le balayage
taux = float(np.nansum(T >= TS)/max(1, np.isfinite(T).sum()))
from math import comb
k, N_ = int(NB[o_best]), int(NS[o_best])
pbin = sum(comb(N_, i)*taux**i*(1-taux)**(N_-i) for i in range(k, N_+1))
print(f"   taux de concordance par pur hasard : {100*taux:.1f} %")
print(f"   obtenir {k} concordances sur {N_} series : p = {pbin:.4f}")

# --------------------------------------------- 2. coincidence avec la poutre 3
print(f"\n[2] la rencontre avec la poutre 3 ({AN_P3}) est-elle fortuite ?")
x0r = diflog(W); x0r = x0r[np.isfinite(x0r)]
F = np.fft.rfft(x0r-x0r.mean()); amp = np.abs(F)
annees_nulles = []
for k_ in range(400):
    ph = RNG.uniform(0, 2*np.pi, len(F)); ph[0] = 0
    y = np.fft.irfft(amp*np.exp(1j*ph), n=len(x0r))
    lw = np.concatenate([[np.log(W[0])], np.log(W[0])+np.cumsum(y)])
    ws = np.clip(np.exp(lw-lw.mean()+np.log(W).mean()), 0.2, 20.0)
    Ts, GLs = scan(ws)
    nbs = np.nansum(Ts >= TS, axis=1); nss = np.isfinite(Ts).sum(axis=1)
    gls = np.where(nbs > 0,
                   np.nan_to_num(np.where(Ts >= TS, GLs, np.nan)).sum(axis=1)
                   / np.maximum(nbs, 1), 0)
    v = np.where(nss >= 5, np.maximum(nbs-1., 0)*np.maximum(gls-55., 0)/10., 0)
    if v.max() > 0:
        annees_nulles.append(int(FIN[int(np.argmax(v))]))
annees_nulles = np.array(annees_nulles)
pc = float((np.abs(annees_nulles-AN_P3) <= 2).mean())
print(f"   {len(annees_nulles)} series de substitution datees au hasard")
print(f"   tombent a +/-2 ans de {AN_P3} dans {100*pc:.1f} % des cas")
print(f"   -> la coincidence poutre 3 / poutre 4 a environ "
      f"1 chance sur {1/max(pc, 1e-9):.0f} d'etre fortuite")

# --------------------------------------------------- 3. series concordantes
print(f"\n[3] series du Lot concordantes a ce calage :")
tt = T[o_best]; gg = GL[o_best]
ordre = np.argsort(np.where(np.isfinite(tt), tt, -9))[::-1]
sites = {}
for j in ordre:
    if not np.isfinite(tt[j]) or tt[j] < TS: continue
    nom = S[j]["name"]; sites[S[j]["file"]] = sites.get(S[j]["file"], 0)+1
    print(f"   t = {tt[j]:5.2f}   GLK {gg[j]:5.1f} %   {nom}   [{S[j]['file']}]")
print("   sites representes :", ", ".join(f"{k} x{v}" for k, v in sites.items()))

json.dump({"annee_dernier_cerne": int(FIN[o_best]),
           "n_series_couvrantes": int(NS[o_best]),
           "n_concordantes": int(NB[o_best]),
           "p_binomial": float(pbin), "taux_hasard": taux,
           "p_coincidence_poutre3": pc,
           "centile_profondeur": float((NS[ok] < NS[o_best]).mean())},
          open(os.path.join(WORK, "poutre4_verif.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(15, 7))
m = (FIN >= 1100) & (FIN <= 1890)
ax[0].plot(FIN[m], NS[m], color="#9d907c", label="series couvrantes")
ax[0].plot(FIN[m], NB[m], color="#3b6ea5", label=f"concordantes (t>={TS})")
ax[0].axvline(1440, color="#c1443c", lw=2); ax[0].legend()
ax[0].set_title("Poutre 4 — profondeur du referentiel et concordances",
                fontweight="bold")
ax[1].hist(annees_nulles, bins=60, color="#9d907c")
ax[1].axvline(AN_P3, color="#c1443c", lw=2, label=f"poutre 3 = {AN_P3}")
ax[1].set_xlabel("annee trouvee pour une serie de substitution"); ax[1].legend()
ax[1].set_title(f"Ou tombe le hasard : {100*pc:.1f} % a +/-2 ans de {AN_P3}",
                fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "poutre4_verif.png"), dpi=115)
print("\n-> diagnostic/poutre4_verif.png")
