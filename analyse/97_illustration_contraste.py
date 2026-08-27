"""Variante haut contraste de la planche : rayon et graduations en cyan.

Le cyan est la teinte opposee au brun-orange du bois, donc la plus lisible.
Un liseré sombre (path effect) garantit la lecture aussi bien sur les zones
claires que sombres. La version d'origine n'est pas touchee.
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
AN0 = 1367
ANS = AN0 + np.arange(len(pos))

# ---------------- image ----------------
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
a = A*ECH; b = B*ECH
H0, W0 = IM.shape[:2]
y0 = int(max(0, min(a[1], b[1]) - 0.55*H0))
y1 = int(min(H0, max(a[1], b[1]) + 0.22*H0))
IM = IM[y0:y1]
a = a - np.array([0, y0]); b = b - np.array([0, y0])
H, W = IM.shape[:2]
u = (b-a)/np.hypot(*(b-a)); n = np.array([-u[1], u[0]])
pxcm = PXCM/K
pt = lambda cm: a + u*cm*pxcm

EV = [
    (1367, "Le Perigord est anglais",
     "Depuis le traite de Bretigny\n(1360), l'Aquitaine revient au\n"
     "roi d'Angleterre. Le Prince Noir\ngouverne depuis Bordeaux."),
    (1377, "Bergerac reprise",
     "Les armees de Charles V\nrefoulent les Anglais dans\n"
     "la vallee de la Dordogne."),
    (1415, "Azincourt",
     "Le desastre francais relance\nla guerre. Le Sud-Ouest\nreste anglais."),
    (1429, "Orleans delivree",
     "Jeanne d'Arc fait basculer\nle royaume ; la reconquete\n"
     "du Sud-Ouest s'engage."),
    (1439, "Dernier cerne mesure",
     "L'arbre a alors au moins\n73 ans. L'aubier situe\n"
     "l'abattage une a trois\ndecennies plus tard."),
]

FOND = "#14100c"; OR = "#e0b970"; CR = "#f5efe3"; GRIS = "#b3a68f"
MES = "#31e2ff"          # cyan : mesures (rayon, cernes, annees)
PAST = "#ff2e63"         # rose vif : reperes d'evenements
NOIR = "#0b0906"
halo = [pe.withStroke(linewidth=3.0, foreground=NOIR, alpha=.85)]
halo_f = [pe.withStroke(linewidth=2.2, foreground=NOIR, alpha=.9)]

F_TIT, F_IMG, F_EV = 0.085, 0.635, 0.28
W_IN = 21.0
H_IN = (W_IN/(W/H))/F_IMG
fig = plt.figure(figsize=(W_IN, H_IN), dpi=150)
fig.patch.set_facecolor(FOND)

ax = fig.add_axes([0, F_EV, 1, F_IMG])
ax.imshow(IM, interpolation="bilinear", aspect="auto")
ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")

ax.plot([a[0], b[0]], [a[1], b[1]], color=MES, lw=1.8, alpha=.85,
        zorder=3, path_effects=halo)
for c, an in zip(pos, ANS):
    p = pt(c); dix = (an % 10 == 0)
    L = 22 if dix else 11
    ax.plot([p[0]-L*n[0], p[0]+L*n[0]], [p[1]-L*n[1], p[1]+L*n[1]],
            color=MES, lw=2.2 if dix else 1.2,
            alpha=1.0 if dix else .8, zorder=4,
            path_effects=halo_f if dix else None)
rot = np.degrees(np.arctan2(u[1], u[0]))
for an in range(1370, 1440, 10):
    p = pt(pos[an-AN0]) - 46*n
    ax.text(p[0], p[1], str(an), color=MES, fontsize=13, ha="center", va="center",
            rotation=rot, fontweight="bold", zorder=5, path_effects=halo)
ax.plot(*a, "o", ms=13, mfc="none", mec=MES, mew=2.6, zorder=5,
        path_effects=halo_f)
pm = a - 54*n
ax.text(pm[0], pm[1], "moelle", color=MES, fontsize=12, style="italic",
        ha="center", va="center", rotation=rot, zorder=5, path_effects=halo)
for k, (an, _, _) in enumerate(EV, 1):
    p = pt(pos[int(np.clip(an-AN0, 0, len(pos)-1))])
    q = p + 92*n
    ax.plot([p[0], q[0]], [p[1], q[1]], color=PAST, lw=2.0, alpha=.95, zorder=6,
            path_effects=halo_f)
    ax.plot(q[0], q[1], "o", ms=28, mfc=PAST, mec="#ffffff", mew=2.0, zorder=7)
    ax.text(q[0], q[1], str(k), color="#fff", fontsize=14, ha="center",
            va="center", fontweight="bold", zorder=8)

bt = fig.add_axes([0, F_EV+F_IMG, 1, F_TIT]); bt.axis("off")
bt.set_xlim(0, 1); bt.set_ylim(0, 1)
bt.text(.035, .62, "UNE POUTRE DE CHENE, DATEE PAR SES CERNES",
        color=CR, fontsize=27, fontweight="bold", va="center")
bt.text(.035, .22,
        "Dordogne 24480   ·   73 cernes mesures sur rayon poncé   ·   "
        "1367 – 1439   ·   largeur moyenne 1,27 mm",
        color=OR, fontsize=13, va="center")
bt.plot([.035, .965], [.06, .06], color=OR, lw=1.1, alpha=.7)

bx = fig.add_axes([0, 0, 1, F_EV]); bx.axis("off")
bx.set_xlim(0, 1); bx.set_ylim(0, 1)
X0, LARGC, GAP = .035, .132, .012
for k, (an, titre, txt) in enumerate(EV):
    x = X0 + k*(LARGC+GAP)
    bx.plot(x+.011, .845, "o", ms=26, mfc=PAST, mec="#ffffff", mew=1.6, zorder=3)
    bx.text(x+.011, .845, str(k+1), color="#fff", fontsize=12.5, ha="center",
            va="center", fontweight="bold", zorder=4)
    bx.text(x+.036, .845, str(an), color=OR, fontsize=17.5, fontweight="bold",
            va="center")
    bx.text(x, .70, titre, color=CR, fontsize=12, fontweight="bold", va="top")
    bx.text(x, .565, txt, color=GRIS, fontsize=9.6, va="top", linespacing=1.65)
    if k < len(EV)-1:
        bx.plot([x+LARGC+GAP/2]*2, [.12, .92], color="#3a3129", lw=1)

xc = X0 + 5*(LARGC+GAP)
bx.add_patch(FancyBboxPatch((xc, .16), .965-xc, .74, boxstyle="round,pad=0.015",
                            facecolor="#1e1711", edgecolor=OR, lw=1.4, zorder=3))
bx.text(xc+.020, .81, "ABATTAGE", color=OR, fontsize=12.5, fontweight="bold",
        va="center", zorder=4)
bx.text(xc+.020, .625, "vers 1454", color=CR, fontsize=30, fontweight="bold",
        va="center", zorder=4)
bx.text(xc+.020, .335,
        "Fourchette 1443 – 1473 selon l'aubier.\n"
        "La bataille de Castillon, a 40 km,\n"
        "met fin a la guerre de Cent Ans en 1453.",
        color=GRIS, fontsize=9.6, va="center", linespacing=1.75, zorder=4)
bx.text(.965, .06,
        "Datation dendrochronologique · referentiel du Lot (CEDRE, releves "
        "C. Perrault) · hypothese centrale",
        color="#7d7160", fontsize=8.5, ha="right", va="center")

p = os.path.join(OUT, "poutre_datee_contraste.png")
fig.savefig(p, facecolor=FOND)
print("->", p)
