"""Controle : moelle, secteur et cercles de rayon constant sur la photo."""
import os, json
import numpy as np
from PIL import Image, ImageDraw
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]
sm = np.load(os.path.join(WORK, "logpolar_shift.npy"))
LJ = json.load(open(os.path.join(WORK, "logpolar.json")))
U0, dU, NTH = LJ["U0"], LJ["dU"], LJ["nth"] if "nth" in LJ else LJ["NTH"]

im = Image.open(os.path.join(PROJ, "sample", "DSC03721.JPG")).convert("RGB")
d = ImageDraw.Draw(im)

# moelle
d.ellipse([CX-28, CY-28, CX+28, CY+28], outline=(255, 40, 40), width=8)
d.line([CX-70, CY, CX+70, CY], fill=(255, 40, 40), width=5)
d.line([CX, CY-70, CX, CY+70], fill=(255, 40, 40), width=5)

deg = np.linspace(-180, 180, NTH, endpoint=False)
TH = np.radians(deg)
S0, S1 = LJ["sect"]

# limites du secteur
for a in (S0, S1):
    t = np.radians(a)
    d.line([CX, CY, CX+3200*np.cos(t), CY+3200*np.sin(t)], fill=(60, 200, 255), width=7)

# courbes "rayon constant apres redressement" : r(theta) = rho * exp(-shift*dU)
sel = (deg >= S0) & (deg <= S1)
for rho in (400, 800, 1200, 1600, 2000, 2400):
    pts = []
    for t, s in zip(TH[sel], sm[sel]):
        r = rho*np.exp(-s*dU)
        pts.append((CX+r*np.cos(t), CY+r*np.sin(t)))
    d.line(pts, fill=(80, 255, 120), width=6)
    # comparaison : cercle parfait (sans redressement)
    pts2 = [(CX+rho*np.cos(t), CY+rho*np.sin(t)) for t in TH[sel]]
    d.line(pts2, fill=(255, 220, 40), width=3)

sc = 0.22
im.resize((int(im.width*sc), int(im.height*sc)), Image.LANCZOS)\
  .save(os.path.join(DIAG, "controle_geometrie.jpg"), quality=92)
print("-> diagnostic/controle_geometrie.jpg")
print("vert = rayon constant apres redressement | jaune = cercle parfait | bleu = limites du secteur")
