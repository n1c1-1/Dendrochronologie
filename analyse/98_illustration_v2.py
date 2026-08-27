# -*- coding: utf-8 -*-
"""Planche du dossier — texte agrandi et accentué.

Génère les DEUX variantes :
  poutre_datee.png            teintes chaudes (or / rouge brique)
  poutre_datee_contraste.png  cyan haute lisibilité
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch
from scipy.ndimage import gaussian_filter

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
OUT = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)

CAL = json.load(open(os.path.join(WORK, "calib.json")))
RED = int(CAL["reduction"]); PXCM = float(CAL["px_par_cm"])
P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
A = np.array(P["A_apercu"]); B = np.array(P["B_apercu"])
AN0 = 1367; ANS = AN0 + np.arange(len(pos))

# ------------------------------------------------ image
PILE = np.load(os.path.join(WORK, "images.npy"), mmap_mode="r")
K = 3
S = np.stack([np.asarray(PILE[k, ::K, ::K], np.float32)/255. for k in range(3)])
g = S.mean(axis=3)
hp = np.array([x-gaussian_filter(x, 12.0) for x in g])
E = np.array([gaussian_filter(h*h, 40.0) for h in hp])
IM = np.take_along_axis(S, np.argmax(E, axis=0)[None, ..., None], 0)[0]
base = gaussian_filter(IM, (45, 45, 0))
IM = np.clip(base + (IM-base)*1.85, 0, 1)
lo, hi = np.percentile(IM, [1.5, 99.2]); IM = np.clip((IM-lo)/(hi-lo), 0, 1)
IM = np.clip(IM*np.array([1.03, 0.96, 0.84]), 0, 1)
ECH = RED/K
a0 = A*ECH; b0 = B*ECH
H0, W0 = IM.shape[:2]
yc0 = int(max(0, min(a0[1], b0[1]) - 0.55*H0))
yc1 = int(min(H0, max(a0[1], b0[1]) + 0.22*H0))
IM = IM[yc0:yc1]
a = a0 - np.array([0, yc0]); b = b0 - np.array([0, yc0])
H, W = IM.shape[:2]
u = (b-a)/np.hypot(*(b-a)); n = np.array([-u[1], u[0]])
pxcm = PXCM/K
pt = lambda cm: a + u*cm*pxcm
rot = np.degrees(np.arctan2(u[1], u[0]))

# ------------------------------------------------ contenu
EV = [
    (1367, "Le Périgord est anglais",
     "Depuis le traité de\nBrétigny (1360), l’Aquitaine\nrevient au roi d’Angleterre.\n"
     "Le Prince Noir gouverne\ndepuis Bordeaux."),
    (1377, "Bergerac reprise",
     "Les armées de Charles V\nrefoulent les Anglais\ndans la vallée de la\nDordogne."),
    (1415, "Azincourt",
     "Le désastre français\nrelance la guerre.\nLe Sud-Ouest reste\nanglais."),
    (1429, "Orléans délivrée",
     "Jeanne d’Arc fait basculer\nle royaume ; la reconquête\ndu Sud-Ouest s’engage."),
    (1439, "Dernier cerne mesuré",
     "L’arbre a alors au moins\n73 ans. L’aubier situe\nl’abattage une à trois\n"
     "décennies plus tard."),
]
FOND = "#14100c"; OR = "#e0b970"; CR = "#f5efe3"; GRIS = "#c2b6a0"
NOIR = "#0b0906"


def planche(nom, MES, PAST):
    halo = [pe.withStroke(linewidth=3.4, foreground=NOIR, alpha=.85)]
    halo_f = [pe.withStroke(linewidth=2.4, foreground=NOIR, alpha=.9)]

    F_TIT, F_EV = 0.095, 0.335
    F_IMG = 1 - F_TIT - F_EV
    W_IN = 21.0
    H_IN = (W_IN/(W/H))/F_IMG
    fig = plt.figure(figsize=(W_IN, H_IN), dpi=150)
    fig.patch.set_facecolor(FOND)

    ax = fig.add_axes([0, F_EV, 1, F_IMG])
    ax.imshow(IM, interpolation="bilinear", aspect="auto")
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

    ax.plot([a[0], b[0]], [a[1], b[1]], color=MES, lw=2.0, alpha=.85, zorder=3,
            path_effects=halo)
    for c, an in zip(pos, ANS):
        p = pt(c); dix = (an % 10 == 0)
        L = 26 if dix else 13
        ax.plot([p[0]-L*n[0], p[0]+L*n[0]], [p[1]-L*n[1], p[1]+L*n[1]],
                color=MES, lw=2.4 if dix else 1.3, alpha=1.0 if dix else .8,
                zorder=4, path_effects=halo_f if dix else None)
    for an in range(1370, 1440, 10):
        p = pt(pos[an-AN0]) - 54*n
        ax.text(p[0], p[1], str(an), color=MES, fontsize=17, ha="center",
                va="center", rotation=rot, fontweight="bold", zorder=5,
                path_effects=halo)
    ax.plot(*a, "o", ms=15, mfc="none", mec=MES, mew=2.8, zorder=5,
            path_effects=halo_f)
    pm = a - 62*n
    ax.text(pm[0], pm[1], "moelle", color=MES, fontsize=15, style="italic",
            ha="center", va="center", rotation=rot, zorder=5, path_effects=halo)
    for k, (an, _, _) in enumerate(EV, 1):
        p = pt(pos[int(np.clip(an-AN0, 0, len(pos)-1))])
        q = p + 104*n
        ax.plot([p[0], q[0]], [p[1], q[1]], color=PAST, lw=2.2, alpha=.95,
                zorder=6, path_effects=halo_f)
        ax.plot(q[0], q[1], "o", ms=34, mfc=PAST, mec="#ffffff", mew=2.2, zorder=7)
        ax.text(q[0], q[1], str(k), color="#fff", fontsize=17, ha="center",
                va="center", fontweight="bold", zorder=8)

    bt = fig.add_axes([0, F_EV+F_IMG, 1, F_TIT]); bt.axis("off")
    bt.set_xlim(0, 1); bt.set_ylim(0, 1)
    bt.text(.032, .64, "UNE POUTRE DE CHÊNE, DATÉE PAR SES CERNES",
            color=CR, fontsize=33, fontweight="bold", va="center")
    bt.text(.032, .24,
            "Dordogne 24480   ·   73 cernes mesurés sur rayon poncé   ·   "
            "1367 – 1439   ·   largeur moyenne 1,27 mm",
            color=OR, fontsize=16.5, va="center")
    bt.plot([.032, .968], [.05, .05], color=OR, lw=1.3, alpha=.75)

    bx = fig.add_axes([0, 0, 1, F_EV]); bx.axis("off")
    bx.set_xlim(0, 1); bx.set_ylim(0, 1)
    X0, LARGC, GAP = .032, .1445, .008
    for k, (an, titre, txt) in enumerate(EV):
        x = X0 + k*(LARGC+GAP)
        bx.plot(x+.0125, .875, "o", ms=32, mfc=PAST, mec="#ffffff", mew=1.8, zorder=3)
        bx.text(x+.0125, .875, str(k+1), color="#fff", fontsize=15, ha="center",
                va="center", fontweight="bold", zorder=4)
        bx.text(x+.042, .875, str(an), color=OR, fontsize=23, fontweight="bold",
                va="center")
        bx.text(x, .715, titre, color=CR, fontsize=15.5, fontweight="bold", va="top")
        bx.text(x, .575, txt, color=GRIS, fontsize=12.5, va="top", linespacing=1.6)
        if k < len(EV)-1:
            bx.plot([x+LARGC+GAP/2]*2, [.10, .95], color="#3a3129", lw=1)

    xc = X0 + 5*(LARGC+GAP)
    bx.add_patch(FancyBboxPatch((xc, .13), .968-xc, .78, boxstyle="round,pad=0.014",
                                facecolor="#1e1711", edgecolor=OR, lw=1.6, zorder=3))
    bx.text(xc+.020, .835, "ABATTAGE", color=OR, fontsize=16, fontweight="bold",
            va="center", zorder=4)
    bx.text(xc+.020, .655, "vers 1454", color=CR, fontsize=38, fontweight="bold",
            va="center", zorder=4)
    bx.text(xc+.020, .355,
            "Fourchette 1443 – 1473\nselon l’aubier conservé.\n"
            "La bataille de Castillon,\nà 40 km, met fin à la\n"
            "guerre de Cent Ans en 1453.",
            color=GRIS, fontsize=12.5, va="center", linespacing=1.6, zorder=4)
    bx.text(.968, .045,
            "Datation dendrochronologique · référentiel du Lot (CEDRE, relevés "
            "C. Perrault) · hypothèse centrale",
            color="#8e8270", fontsize=11, ha="right", va="center")

    p = os.path.join(OUT, nom)
    fig.savefig(p, facecolor=FOND); plt.close(fig)
    print(f"-> {p}   ({W_IN:.0f} x {H_IN:.1f} pouces)")


planche("poutre_datee.png", "#e0b970", "#d4693f")
planche("poutre_datee_contraste.png", "#31e2ff", "#ff2e63")
