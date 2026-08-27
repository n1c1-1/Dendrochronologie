# -*- coding: utf-8 -*-
"""Planche A4 portrait — conçue aux dimensions réelles d'impression.

Les tailles de police sont les tailles IMPRIMÉES : le corps de texte est à
11 pt, lisible sur un tableau. Sortie en 300 dpi.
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
yc0 = int(max(0, min(a0[1], b0[1]) - 0.50*H0))
yc1 = int(min(H0, max(a0[1], b0[1]) + 0.20*H0))
IM = IM[yc0:yc1]
a = a0 - np.array([0, yc0]); b = b0 - np.array([0, yc0])
H, W = IM.shape[:2]
u = (b-a)/np.hypot(*(b-a)); n = np.array([-u[1], u[0]])
pxcm = PXCM/K
pt = lambda cm: a + u*cm*pxcm
rot = np.degrees(np.arctan2(u[1], u[0]))
print(f"photo {W}x{H}, aspect {W/H:.2f}")

EV = [
    (1367, "Le Périgord est anglais",
     "L’Aquitaine revient au roi d’Angleterre par le traité de Brétigny."),
    (1377, "Bergerac reprise par les Français",
     "Les armées de Charles V refoulent les Anglais dans la vallée."),
    (1415, "Azincourt",
     "Le désastre français relance la guerre. Le Sud-Ouest reste anglais."),
    (1429, "Orléans délivrée",
     "Jeanne d’Arc fait basculer le royaume ; la reconquête s’engage."),
    (1439, "Dernier cerne mesuré",
     "L’arbre a alors au moins 73 ans sur ce rayon."),
]

FOND = "#14100c"; OR = "#e0b970"; CR = "#f7f2e7"; GRIS = "#cabda6"
NOIR = "#0b0906"

def planche(nom, MES, PAST):
    halo = [pe.withStroke(linewidth=2.6, foreground=NOIR, alpha=.9)]
    halo_f = [pe.withStroke(linewidth=1.9, foreground=NOIR, alpha=.9)]

    LARG, HAUT = 8.27, 11.69                    # A4 portrait, en pouces
    fig = plt.figure(figsize=(LARG, HAUT), dpi=300)
    fig.patch.set_facecolor(FOND)

    h_img = (LARG*0.94)/(W/H)                   # hauteur de la photo
    y_img = 1 - 0.115 - h_img/HAUT              # sous le bandeau titre

    # ---- titre ----
    bt = fig.add_axes([0, 1-0.115, 1, 0.115]); bt.axis("off")
    bt.set_xlim(0, 1); bt.set_ylim(0, 1)
    bt.text(.055, .68, "UNE POUTRE DE CHÊNE", color=CR, fontsize=21,
            fontweight="bold", va="center")
    bt.text(.055, .43, "DATÉE PAR SES CERNES", color=CR, fontsize=21,
            fontweight="bold", va="center")
    bt.text(.055, .17, "Dordogne 24480   ·   73 cernes mesurés sur rayon poncé"
            "   ·   1367 – 1439", color=OR, fontsize=10.5, va="center")
    bt.plot([.055, .945], [.045, .045], color=OR, lw=1.0, alpha=.75)

    # ---- photo ----
    ax = fig.add_axes([0.03, y_img, 0.94, h_img/HAUT])
    ax.imshow(IM, interpolation="bilinear", aspect="auto")
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
    ax.plot([a[0], b[0]], [a[1], b[1]], color=MES, lw=1.5, alpha=.9, zorder=3,
            path_effects=halo)
    for c, an in zip(pos, ANS):
        p = pt(c); dix = (an % 10 == 0)
        L = 30 if dix else 15
        ax.plot([p[0]-L*n[0], p[0]+L*n[0]], [p[1]-L*n[1], p[1]+L*n[1]],
                color=MES, lw=1.9 if dix else 1.0, alpha=1.0 if dix else .8,
                zorder=4, path_effects=halo_f if dix else None)
    for an in range(1370, 1440, 10):
        p = pt(pos[an-AN0]) - 62*n
        ax.text(p[0], p[1], str(an), color=MES, fontsize=8.5, ha="center",
                va="center", rotation=rot, fontweight="bold", zorder=5,
                path_effects=halo)
    ax.plot(*a, "o", ms=8, mfc="none", mec=MES, mew=1.8, zorder=5,
            path_effects=halo_f)
    pm = a - 70*n
    ax.text(pm[0], pm[1], "moelle", color=MES, fontsize=8, style="italic",
            ha="center", va="center", rotation=rot, zorder=5, path_effects=halo)
    for k, (an, _, _) in enumerate(EV, 1):
        p = pt(pos[int(np.clip(an-AN0, 0, len(pos)-1))])
        q = p + 120*n
        ax.plot([p[0], q[0]], [p[1], q[1]], color=PAST, lw=1.5, alpha=.95,
                zorder=6, path_effects=halo_f)
        ax.plot(q[0], q[1], "o", ms=19, mfc=PAST, mec="#ffffff", mew=1.4, zorder=7)
        ax.text(q[0], q[1], str(k), color="#fff", fontsize=10, ha="center",
                va="center", fontweight="bold", zorder=8)

    # ---- liste des événements ----
    bx = fig.add_axes([0, 0, 1, y_img]); bx.axis("off")
    bx.set_xlim(0, 1); bx.set_ylim(0, 1)
    y = .935
    for k, (an, titre, txt) in enumerate(EV, 1):
        bx.plot(.085, y, "o", ms=22, mfc=PAST, mec="#ffffff", mew=1.4, zorder=3)
        bx.text(.085, y, str(k), color="#fff", fontsize=11.5, ha="center",
                va="center", fontweight="bold", zorder=4)
        bx.text(.140, y, str(an), color=OR, fontsize=17, fontweight="bold",
                va="center")
        bx.text(.235, y, titre, color=CR, fontsize=13, fontweight="bold",
                va="center")
        bx.text(.140, y-.048, txt, color=GRIS, fontsize=11.5, va="center")
        y -= .118

    bx.add_patch(FancyBboxPatch((.055, .105), .89, .215,
                                boxstyle="round,pad=0.012", facecolor="#1e1711",
                                edgecolor=OR, lw=1.4, zorder=3))
    bx.text(.090, .272, "ABATTAGE", color=OR, fontsize=13, fontweight="bold",
            va="center", zorder=4)
    bx.text(.090, .195, "vers 1454", color=CR, fontsize=30, fontweight="bold",
            va="center", zorder=4)
    bx.text(.395, .262, "Fourchette 1443 – 1473 selon l’aubier conservé.",
            color=GRIS, fontsize=11.5, va="center", zorder=4)
    bx.text(.395, .205, "La bataille de Castillon, à 40 km, met fin",
            color=GRIS, fontsize=11.5, va="center", zorder=4)
    bx.text(.395, .155, "à la guerre de Cent Ans en 1453.",
            color=GRIS, fontsize=11.5, va="center", zorder=4)
    bx.text(.085, .045,
            "Datation dendrochronologique · référentiel du Lot "
            "(CEDRE, relevés C. Perrault) · hypothèse centrale",
            color="#9d907c", fontsize=9, va="center", zorder=4)

    p = os.path.join(OUT, nom)
    try:
        fig.savefig(p, facecolor=FOND)
    except OSError:            # fichier ouvert ailleurs : on ecrit a cote
        p = p.replace(".png", "_v2.png")
        fig.savefig(p, facecolor=FOND)
        print("   (fichier d origine verrouille, ecrit sous un autre nom)")
    plt.close(fig)
    print(f"-> {p}   A4 portrait, 300 dpi")

planche("poutre_datee_A4.png", "#e8c37a", "#d4693f")
planche("poutre_datee_A4_contraste.png", "#31e2ff", "#ff2e63")
