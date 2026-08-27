# -*- coding: utf-8 -*-
"""Figure de synchronisation : la poutre superposée aux séries du Lot
qui concordent, sur l'axe des années.
"""
import os, json, glob, re, itertools
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
OUT = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
MINOV, TS = 45, 3.5

# ---------------- corpus ----------------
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

def bpi(v, n=5):
    """indice de Baillie-Pilcher : lisible, c'est la courbe classique"""
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return 100.0*v/np.clip(mm, 1e-6, None)

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan)      # diflog, pour le calage
BPM = np.full((NY, len(S)), np.nan)      # indice BP, pour l'affichage
SGN = np.full((NY, len(S)), np.nan)      # signes, pour la Gleichlaufigkeit
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    d = diflog(v); IDX[a:a+len(d), j] = d
    BPM[a:a+len(v), j] = bpi(v)
    sg = np.sign(np.diff(v)); SGN[a:a+len(sg), j] = sg
MSK = np.isfinite(IDX); IDX0 = np.nan_to_num(IDX)
MSG = np.isfinite(SGN); SGN0 = np.nan_to_num(SGN)

# --------- serie de la poutre : moyenne des rayons, via le module ---------
# Le calage vient de dendro.py, pas d'un critere maison : sinon cette figure
# affiche une annee et les rapports une autre. C'est arrive (1438 ici, 1439
# partout ailleurs) parce que le critere local etait argmax(nb + GLK/1000).
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendro as DD

CORPUS = DD.charger_corpus(D46, silencieux=True)
RAY = [DD.charger_projet(f)
       for f in sorted(glob.glob(os.path.join(WORK, "projets", "*.json")))]
W, _info = DD.serie_moyenne([r["largeurs_mm"] for r in RAY])
_lags, _ = DD.coherence_decalages([r["largeurs_mm"] for r in RAY])
r_ab = list(_lags.values())[0]["r"] if _lags else float("nan")
print(f"serie moyenne : {len(W)} largeurs, r(A,B) = {r_ab:.3f}")
_d = DD.dater(CORPUS, W, minov=MINOV, ts=TS)
if _d is None: raise SystemExit("aucun calage")
O_MODULE = _d["offset"]

# ---------------- calage ----------------
x = diflog(W); mx = np.isfinite(x); x0 = np.nan_to_num(x); n_ = len(x)
nb = np.zeros(NY, int); GL = np.zeros(NY)
TT = np.full((NY, len(S)), np.nan)
for o in range(NY-n_+1):
    M = MSK[o:o+n_] & mx[:, None]
    cnt = M.sum(axis=0).astype(float); good = cnt >= MINOV
    if good.sum() < 3: continue
    Yv = IDX0[o:o+n_]*M; Xm = x0[:, None]*M
    sx_ = Xm.sum(0); sy_ = Yv.sum(0)
    sxx = (Xm*x0[:, None]).sum(0); syy = (Yv*Yv).sum(0); sxy = (Xm*Yv).sum(0)
    num = cnt*sxy - sx_*sy_
    den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)*np.maximum(cnt*syy-sy_**2, 1e-12))
    r_ = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
    t = r_*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r_*r_)
    TT[o] = np.where(good, t, np.nan)
    hit = good & (t >= TS)
    nb[o] = int(hit.sum())
    G = MSG[o:o+n_-1]
    sxs = np.sign(np.diff(W))
    eg = (SGN0[o:o+n_-1] == sxs[:, None])
    tie = (SGN0[o:o+n_-1] == 0) | (sxs[:, None] == 0)
    accm = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*G
    tot = G.sum(axis=0)
    glk = np.where(tot > 25, 100.0*accm.sum(axis=0)/np.maximum(tot, 1), 50.)
    GL[o] = float(glk[hit].mean()) if hit.any() else float(glk[good].mean())
o = O_MODULE                     # calage retenu par dendro.dater
AN0 = Y0+o; AN1 = AN0+len(W)-1   # dernier cerne : Y0+o+L-1
tt = TT[o]
conc = np.argsort(np.where(np.isfinite(tt), tt, -9))[::-1]
conc = [j for j in conc if np.isfinite(tt[j]) and tt[j] >= TS][:8]
print(f"calage : {AN0} - {AN1} | {nb[o]} series a t>={TS} | t max {np.nanmax(tt):.2f} | GLK {GL[o]:.1f} %")
for j in conc[:6]:
    print(f"   t={tt[j]:5.2f}  {S[j]['name']}")

ANS = np.arange(AN0, AN0+len(W))
POUTRE = bpi(W)
REFS = BPM[o:o+len(W), conc]                 # indices BP des series concordantes
with np.errstate(invalid="ignore"):
    REFM = np.nanmean(BPM[o:o+len(W)], axis=1)   # moyenne de TOUT le corpus

# ---------------- figure ----------------
FOND = "#14100c"; OR = "#e0b970"; CR = "#f7f2e7"; GRIS = "#9d907c"
CY = "#31e2ff"; RG = "#ff2e63"
fig = plt.figure(figsize=(13.5, 8.6), dpi=200)
fig.patch.set_facecolor(FOND)

ax1 = fig.add_axes([.075, .555, .90, .295])
ax2 = fig.add_axes([.075, .285, .90, .225], sharex=ax1)
ax3 = fig.add_axes([.075, .105, .90, .145], sharex=ax1)
for a_ in (ax1, ax2, ax3):
    a_.set_facecolor("#1a1410")
    for sp in a_.spines.values(): sp.set_color("#4a4036")
    a_.tick_params(colors=GRIS, labelsize=9)
    a_.grid(alpha=.14, color=GRIS)

# --- 1. largeurs brutes ---
ax1.fill_between(ANS, 0, W, color=CY, alpha=.30, lw=0)
ax1.plot(ANS, W, color=CY, lw=1.7)
ax1.set_ylabel("largeur de cerne\n(mm)", color=CR, fontsize=10)
ax1.set_title("LA POUTRE — croissance annuelle mesurée", color=CR,
              fontsize=12, fontweight="bold", loc="left", pad=8)
ax1.set_ylim(0, max(W)*1.12)

# --- 2. superposition des indices ---
for k, j in enumerate(conc):
    ax2.plot(ANS, REFS[:, k], color=OR, lw=.8, alpha=.42)
ax2.plot(ANS, np.nanmean(REFS, axis=1), color=OR, lw=2.4,
         label=f"moyenne des {len(conc)} séries du Lot concordantes")
ax2.plot(ANS, POUTRE, color=CY, lw=2.4, label="la poutre (Dordogne)")
ax2.axhline(100, color=GRIS, lw=.7, alpha=.5)
ax2.set_ylabel("indice de croissance\n(base 100)", color=CR, fontsize=10)
lg = ax2.legend(loc="upper left", fontsize=9.5, framealpha=.25,
                facecolor="#241c15", edgecolor="#4a4036")
for t_ in lg.get_texts(): t_.set_color(CR)
ax2.set_title("SYNCHRONISATION — les deux courbes suivent les mêmes années",
              color=CR, fontsize=12, fontweight="bold", loc="left", pad=8)

# --- 3. accord annee par annee ---
d1 = np.sign(np.diff(POUTRE)); d2 = np.sign(np.diff(np.nanmean(REFS, axis=1)))
acc = (d1 == d2)
ax3.bar(ANS[1:][acc], np.ones(acc.sum()), width=.9, color="#4ad991", lw=0)
ax3.bar(ANS[1:][~acc], np.ones((~acc).sum()), width=.9, color="#6b3a3a", lw=0)
ax3.set_yticks([]); ax3.set_ylim(0, 1.35)
ax3.set_xlabel("année", color=CR, fontsize=10.5, labelpad=2)
pct = 100*acc.mean()
ax3.set_title(f"ACCORD DES VARIATIONS — {pct:.0f} % des années évoluent dans le "
              f"même sens (vert)", color=CR, fontsize=11, fontweight="bold",
              loc="left", pad=6)

ax1.set_xlim(AN0-1, AN1+1)
for a_ in (ax1, ax2):
    plt.setp(a_.get_xticklabels(), visible=False)

fig.text(.075, .955, "SYNCHRONISATION AVEC LE RÉFÉRENTIEL DU LOT",
         color=CR, fontsize=15.5, fontweight="bold", va="center")
fig.text(.975, .955,
         f"{AN0} – {AN1}   ·   t max {np.nanmax(tt):.2f}   ·   "
         f"{nb[o]} séries concordantes   ·   GLK {GL[o]:.0f} %",
         color=OR, fontsize=11, ha="right", va="center")
fig.text(.075, .028,
         "Chêne · 73 cernes · moyenne de deux rayons (r = "
         f"{r_ab:.2f}) · indices de Baillie-Pilcher · hypothèse centrale",
         color=GRIS, fontsize=9, va="center")

p = os.path.join(OUT, "synchronisation.png")
fig.savefig(p, facecolor=FOND); plt.close(fig)
print("->", p)
