"""Etape 12 : livrables — photo annotee verifiable + courbes."""
import os, json
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail")
OUT  = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)
J    = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]
SER  = json.load(open(os.path.join(WORK, "series.json")))
DAT  = json.load(open(os.path.join(WORK, "datation.json")))

COLS = {"R1": (255, 59, 48), "R2": (255, 149, 0), "R3": (255, 214, 10),
        "R4": (52, 199, 89), "R5": (0, 199, 190), "R6": (191, 90, 242)}

def font(sz):
    for p in (r"C:\Windows\Fonts\segoeuib.ttf", r"C:\Windows\Fonts\arialbd.ttf"):
        if os.path.exists(p):
            try: return ImageFont.truetype(p, sz)
            except Exception: pass
    return ImageFont.load_default()

# ---------- 1. photo annotee ----------
im = Image.open(os.path.join(PROJ, "sample", "DSC03721.JPG")).convert("RGB")
d  = ImageDraw.Draw(im)
for nom, s in SER.items():
    a = np.radians(s["angle"]); u = np.array([np.cos(a), np.sin(a)])
    n = np.array([-u[1], u[0]]); col = COLS[nom]
    d.line([CX+s["r0"]*u[0], CY+s["r0"]*u[1],
            CX+s["r1"]*u[0], CY+s["r1"]*u[1]], fill=col, width=4)
    for k, r in enumerate(s["r_ring"]):
        p = np.array([CX, CY]) + r*u
        L = 46 if k % 10 else 78
        w = 5 if k % 10 else 9
        d.line([p[0]-L*n[0], p[1]-L*n[1], p[0]+L*n[0], p[1]+L*n[1]],
               fill=col, width=w)
        if k % 10 == 0 and k > 0:
            q = p + 118*n
            d.text((q[0], q[1]), str(k), fill=col, font=font(58), anchor="mm")
    e = np.array([CX, CY]) + (s["r1"]+95)*u
    d.text((e[0], e[1]), f"{nom} ({len(s['r_ring'])})", fill=col,
           font=font(74), anchor="mm")
d.ellipse([CX-30, CY-30, CX+30, CY+30], outline=(255, 255, 255), width=10)
d.ellipse([CX-30, CY-30, CX+30, CY+30], outline=(0, 0, 0), width=4)
d.text((CX, CY+95), "moelle", fill=(255, 255, 255), font=font(62), anchor="mm")
im.save(os.path.join(OUT, "cernes_annotes_pleine_resolution.jpg"), quality=90)
im.resize((2400, int(im.height*2400/im.width)), Image.LANCZOS)\
  .save(os.path.join(OUT, "cernes_annotes.jpg"), quality=92)
print("-> livrables/cernes_annotes.jpg (+ pleine resolution)")

# ---------- 2. zooms de verification ----------
fig, axes = plt.subplots(3, 1, figsize=(17, 13))
src = np.asarray(Image.open(os.path.join(PROJ, "sample", "DSC03721.JPG")).convert("L"))
from scipy.ndimage import map_coordinates
for ax, nom in zip(axes, ("R4", "R5", "R6")):
    s = SER[nom]
    a = np.radians(s["angle"]); u = np.array([np.cos(a), np.sin(a)])
    n = np.array([-u[1], u[0]])
    r = np.arange(s["r0"], s["r1"], 0.5); off = np.arange(-70, 71, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(src.astype(float), [Y, X], order=1, mode="constant", cval=0)
    ax.imshow(V.T, aspect="auto", cmap="gray",
              extent=[r[0], r[-1], -70, 70],
              vmin=np.percentile(V, 2), vmax=np.percentile(V, 98))
    for k, rr in enumerate(s["r_ring"]):
        ax.plot([rr, rr], [-70, -40], color="#ff3b30", lw=1.4)
        ax.plot([rr, rr], [40, 70], color="#ff3b30", lw=1.4)
        if k % 10 == 0:
            ax.text(rr, 0, str(k), color="#ffd60a", fontsize=8, ha="center",
                    va="center", fontweight="bold")
    ax.set_yticks([]); ax.set_ylabel(f"{nom}  ({s['angle']:.0f} deg)\n"
                                     f"{len(s['r_ring'])} cernes", fontweight="bold")
axes[-1].set_xlabel("rayon depuis la moelle (px)")
axes[0].set_title("VERIFICATION — ruban radial deroule et limites de cernes detectees\n"
                  "(chaque trait rouge doit tomber sur une bande sombre)",
                  fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "verification_rubans.png"), dpi=110)
print("-> livrables/verification_rubans.png")

# ---------- 3. courbes ----------
fig = plt.figure(figsize=(16, 11))
gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.2, 1], hspace=.38)

ax = fig.add_subplot(gs[0])
for nom, s in SER.items():
    w = np.array(s["widths"], float)
    ax.plot(np.arange(1, len(w)+1), w, lw=1.2,
            color=np.array(COLS[nom])/255, label=f"{nom} ({len(w)+1} cernes)")
ax.set_xlabel("n° de cerne depuis la moelle"); ax.set_ylabel("largeur (px)")
ax.legend(ncol=6, fontsize=8); ax.grid(alpha=.3)
ax.set_title("A. Series de largeurs de cernes mesurees sur 6 rayons — "
             "elles ne se superposent pas : c'est le probleme", fontweight="bold")

ax = fig.add_subplot(gs[1])
for nom in SER:
    if nom not in DAT: continue
    ax.axvline(DAT[nom]["fin"], color=np.array(COLS[nom])/255, lw=2, alpha=.8)
    ax.text(DAT[nom]["fin"], 5.6, f"{nom}\n{DAT[nom]['fin']}", fontsize=8,
            ha="center", color=np.array(COLS[nom])/255, fontweight="bold")
ax.axhspan(0, 4.09, color="#c1443c", alpha=.13)
ax.axhline(4.09, color="#c1443c", ls="--", lw=1.5)
ax.axhline(5.0, color="#4a8c5f", ls="--", lw=1.5)
ax.text(1030, 4.2, "90e centile du HASARD PUR (t=4.09)", color="#8c2f28", fontsize=9)
ax.text(1030, 5.1, "seuil de datation fiable (t=5)", color="#2f5c3d", fontsize=9)
for nom in SER:
    if nom in DAT:
        ax.plot(DAT[nom]["fin"], DAT[nom]["t"], "o", ms=11,
                color=np.array(COLS[nom])/255, mec="k", mew=1)
ax.set_xlim(1000, 1900); ax.set_ylim(0, 6.2)
ax.set_xlabel("annee proposee pour le dernier cerne"); ax.set_ylabel("t de Baillie-Pilcher")
ax.grid(alpha=.3)
ax.set_title("B. Meilleur score de chaque rayon contre le referentiel du Lot — "
             "tous sous le bruit, et tous en desaccord", fontweight="bold")

ax = fig.add_subplot(gs[2])
lbl = ["code teste sur\nseries connues", "avec bruit 15 %", "+ 1 cerne\nmanque",
       "MA mesure\n(desaccord 31 %)"]
val = [33, 9, 0, 0]
b = ax.barh(lbl, val, color=["#4a8c5f", "#e0a33a", "#c1443c", "#c1443c"])
for r, v in zip(b, val):
    ax.text(v+0.7, r.get_y()+r.get_height()/2, f"{v} %", va="center", fontweight="bold")
ax.set_xlim(0, 40); ax.set_xlabel("% de datations correctes")
ax.set_title("C. Controle : le code sait dater — c'est la mesure sur photo qui echoue",
             fontweight="bold")
plt.savefig(os.path.join(OUT, "courbes_datation.png"), dpi=110, bbox_inches="tight")
print("-> livrables/courbes_datation.png")

# ---------- 4. series au format standard ----------
with open(os.path.join(OUT, "series_mesurees.csv"), "w", encoding="utf-8") as f:
    f.write("rayon,angle_deg,n_cerne,rayon_px,largeur_px\n")
    for nom, s in SER.items():
        rr = s["r_ring"]
        for k in range(len(rr)):
            w = (rr[k]-rr[k-1]) if k else ""
            f.write(f"{nom},{s['angle']:.0f},{k+1},{rr[k]:.1f},{w if w=='' else f'{w:.1f}'}\n")
print("-> livrables/series_mesurees.csv")
