# -*- coding: utf-8 -*-
"""Figure pedagogique du README : les quatre prises de vue et leur fusion.

Les photographies d'origine ne sont pas dans le depot (plusieurs Go de RAW).
Cette figure est donc construite depuis la pile deja developpee et recalee
d'un jeu preparé, puis versionnee : elle illustre la marche a suivre pour
quelqu'un qui n'a pas les originaux.

    python analyse/B4_figure_prise_de_vue.py
-> livrables/prise_de_vue.jpg
"""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendro as D

RACINE = D.RACINE
OUT = os.path.join(RACINE, "livrables"); os.makedirs(OUT, exist_ok=True)
JEU = os.path.join(RACINE, "travail4", "jeux", "poutre_maison")

cal = json.load(open(os.path.join(JEU, "calib.json"), encoding="utf-8"))
pile = np.load(os.path.join(JEU, "images.npy"), mmap_mode="r")
fus = np.load(os.path.join(JEU, "apercu.npy"))
i_regle = cal.get("echelle", 0)
i_ecl = [k for k in cal.get("fusion", []) if k != i_regle]
RD = max(1, max(pile.shape[1:3])//1100)


def vue(k):
    a = np.asarray(pile[k, ::RD, ::RD], np.float32)/255.
    lo, hi = np.percentile(a, [1, 99])
    return np.clip((a-lo)/(hi-lo), 0, 1)


fig = plt.figure(figsize=(10.5, 5.4), dpi=175)
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.5], hspace=.16, wspace=.06,
                      left=.008, right=.992, top=.90, bottom=.075)

CAD_R = "#c1443c"     # la vue a la regle : mise a part
CAD_E = "#3b6ea5"     # les eclairages
CAD_F = "#2e7d32"     # le resultat


def panneau(ax, img, titre, coul, sous=""):
    ax.imshow(img)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(coul); s.set_linewidth(1.8)
    ax.set_title(titre, fontsize=8.5, fontweight="bold", color=coul,
                 loc="left", pad=3.5)
    if sous:
        ax.set_xlabel(sous, fontsize=7, color="#555", labelpad=2)


# vue a la regle, en haut a gauche
panneau(fig.add_subplot(gs[0, 0]), vue(i_regle),
        "1.  Avec la règle", CAD_R,
        "sert uniquement à l'échelle — exclue de la fusion")

# trois eclairages
for n, (pos, k) in enumerate(zip([gs[0, 1], gs[1, 0], gs[1, 1]], i_ecl)):
    panneau(fig.add_subplot(pos), vue(k), f"{n+2}.  Éclairage {n+1}", CAD_E,
            "lumière rasante, direction différente")

# la fusion
panneau(fig.add_subplot(gs[:, 2]), fus, "5.  Fusion des trois éclairages",
        CAD_F, "l'image de travail : les cernes sont lisibles partout")

fig.suptitle("Les quatre prises de vue, appareil immobile sur pied",
             fontsize=10.5, fontweight="bold", y=.975)
p = os.path.join(OUT, "prise_de_vue.jpg")
fig.savefig(p, facecolor="white", pil_kwargs={"quality": 88})
plt.close(fig)
print("->", os.path.relpath(p, RACINE),
      f"({os.path.getsize(p)/1024:.0f} Ko)")
