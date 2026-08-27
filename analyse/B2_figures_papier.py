# -*- coding: utf-8 -*-
"""Figures du papier : les poutres avec les rayons mesures, et les series.

    python analyse/B2_figures_papier.py
-> livrables/papier_fig1_poutres.png
   livrables/papier_fig2_series.png
   livrables/papier_fig3_datation.png
"""
import os, sys, json, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patheffects import withStroke

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendro as D

RACINE = D.RACINE
OUT = os.path.join(RACINE, "livrables"); os.makedirs(OUT, exist_ok=True)
COUL = ["#ff3b30", "#0a84ff", "#34c759"]


def charger(dossier, motif):
    ap = np.load(os.path.join(dossier, "apercu.npy"))
    pj = [json.load(open(p, encoding="utf-8"))
          for p in sorted(glob.glob(os.path.join(dossier, "projets", motif)))]
    return ap, pj


# ------------------------------------------------ figure 1 : les poutres
P3 = charger(os.path.join(RACINE, "travail4"), "*.json")
P4 = charger(os.path.join(RACINE, "travail4", "jeux", "sample04"), "*.json")

# empilees verticalement : dans une colonne de 84 mm, cote a cote les rend
# illisibles
fig, ax = plt.subplots(2, 1, figsize=(4.6, 6.4), dpi=200)
for a, (ap, pj), titre in zip(ax, (P3, P4),
                              ("(a)  Poutre 3 — 2 rayons",
                               "(b)  Poutre 4 — 3 rayons")):
    a.imshow(ap)
    for k, d in enumerate(pj):
        A, B = d["A_apercu"], d["B_apercu"]
        c = COUL[k % len(COUL)]
        a.plot([A[0], B[0]], [A[1], B[1]], "-", color=c, lw=1.6, alpha=.95,
               solid_capstyle="round")
        a.plot(*A, "o", ms=5, mfc="none", mec=c, mew=1.6)
        a.plot(*B, "o", ms=5, mfc=c, mec="white", mew=.8)
        n = len(d["positions_cm"])
        # etiquettes echelonnees le long du rayon : deux rayons voisins
        # portent sinon leur texte au meme endroit
        f = (.40, .70, .55)[k % 3]
        mx, my = A[0]+f*(B[0]-A[0]), A[1]+f*(B[1]-A[1])
        t = a.text(mx, my, f"R{k+1} · {n} cernes", color=c, fontsize=7.2,
                   fontweight="bold", ha="center", va="bottom",
                   rotation=np.degrees(np.arctan2(B[1]-A[1], B[0]-A[0])),
                   rotation_mode="anchor")
        t.set_path_effects([withStroke(linewidth=2, foreground="white")])
    a.set_title(titre, fontsize=9, fontweight="bold", loc="left", pad=3)
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_color("#999")
fig.tight_layout(h_pad=1.2)
p1 = os.path.join(OUT, "papier_fig1_poutres.jpg")
fig.savefig(p1, facecolor="white", dpi=170, pil_kwargs={"quality": 90})
plt.close(fig)
print("->", os.path.relpath(p1, RACINE))

# ------------------------------------------------ figure 2 : les series
fig, ax = plt.subplots(1, 2, figsize=(9.2, 2.9), dpi=200)
for a, (ap, pj), titre in zip(ax, (P3, P4),
                              ("(a)  Poutre 3", "(b)  Poutre 4")):
    W = [np.diff(np.array(d["positions_cm"], float))*10 for d in pj]
    for k, w in enumerate(W):
        a.plot(np.arange(1, len(w)+1), w, lw=.9, color=COUL[k % len(COUL)],
               alpha=.75, label=f"R{k+1}")
    if len(W) > 1:
        M, _ = D.serie_moyenne(W)
        a.plot(np.arange(1, len(M)+1), M, lw=1.9, color="#111",
               label="moyenne")
    a.set_xlabel("cerne depuis la moelle", fontsize=7)
    a.set_ylabel("largeur (mm)", fontsize=7)
    a.tick_params(labelsize=6.5)
    a.grid(alpha=.25, lw=.5)
    a.legend(fontsize=6, frameon=False, ncol=4)
    a.set_title(titre, fontsize=8, fontweight="bold", loc="left", pad=4)
fig.tight_layout()
p2 = os.path.join(OUT, "papier_fig2_series.png")
fig.savefig(p2, facecolor="white"); plt.close(fig)
print("->", os.path.relpath(p2, RACINE))

# ------------------------------------------------ figure 3 : la datation
C = D.charger_corpus(silencieux=True)
W4 = [np.diff(np.array(d["positions_cm"], float))*10 for d in P4[1]]
M4, _ = D.serie_moyenne(W4)
b = D.balayage(C, M4, minov=28)
ans = C.Y0+np.arange(C.NY)+len(M4)-1
d = D.dater(C, M4, minov=28)

fig, ax = plt.subplots(1, 2, figsize=(9.2, 2.9), dpi=200)
m = (ans >= 1100) & (ans <= 1890)
ax[0].fill_between(ans[m], 0, b["score"][m], color="#3b6ea5", lw=0)
ax[0].axvline(d["annee"], color="#c1443c", lw=1.1)
ax[0].annotate(f"{d['annee']}", (d["annee"], d["score"]), color="#c1443c",
               fontsize=7.5, fontweight="bold", xytext=(4, -2),
               textcoords="offset points")
ax[0].set_xlabel("annee du dernier cerne", fontsize=7)
ax[0].set_ylabel("score de calage", fontsize=7)
ax[0].set_title("(a)  Balayage du referentiel", fontsize=8,
                fontweight="bold", loc="left", pad=4)

ms = D.matchs(C, M4, d["annee"], minov=28)
j = ms[0]["indice"]
ref = np.asarray(C.series[j]["vals"], float)
o = int(C.series[j]["ORI"])
a0 = d["annee"]-len(M4)+1
y = np.arange(a0, d["annee"]+1)
i0 = max(0, a0-o); i1 = min(len(ref), d["annee"]-o+1)
yy = np.arange(o+i0, o+i1)


def bpi(v, n=5):
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return 100.0*v/np.clip(mm, 1e-6, None)


ax[1].plot(y, bpi(M4), lw=1.4, color="#c1443c", label="poutre 4 (moyenne)")
ax[1].plot(yy, bpi(ref[i0:i1]), lw=1.4, color="#3b6ea5",
           label=f"{ms[0]['serie']}  (t = {ms[0]['t']:.2f})")
ax[1].axhline(100, color="#888", lw=.5)
ax[1].set_xlabel("annee", fontsize=7)
ax[1].set_ylabel("indice (base 100)", fontsize=7)
ax[1].legend(fontsize=6, frameon=False)
ax[1].set_title("(b)  Superposition au meilleur accord", fontsize=8,
                fontweight="bold", loc="left", pad=4)
for a in ax: a.tick_params(labelsize=6.5); a.grid(alpha=.25, lw=.5)
fig.tight_layout()
p3 = os.path.join(OUT, "papier_fig3_datation.png")
fig.savefig(p3, facecolor="white"); plt.close(fig)
print("->", os.path.relpath(p3, RACINE))
print(f"\ncalage : {d['annee']}, score {d['score']:.1f}, {d['nb']:.0f} "
      f"concordances, GLK {d['glk']:.1f} %, t {d['t_max']:.2f}")
