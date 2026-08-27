"""Etape 7 : delimitation de la face de coupe (composante connexe contenant
la moelle), pour savoir ou s'arrete reellement le bois mesurable."""
import os, json
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from skimage.morphology import remove_small_holes, remove_small_objects, binary_closing, disk

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = int(round(J["cx"])), int(round(J["cy"]))

# travail en resolution reduite : plus rapide et plus stable
F = 4
g = G[::F, ::F]
print("masque calcule sur", g.shape)

# le bois eclaire est clair ; le fond vegetal et les ombres sont sombres
thr = 0.22
m = g > thr
m = binary_closing(m, disk(6))
m = remove_small_holes(m, 40000)
m = remove_small_objects(m, 40000)

lab, n = ndi.label(m)
comp = lab[CY//F, CX//F]
print(f"{n} composantes ; celle de la moelle = {comp}")
if comp == 0:
    ys, xs = np.nonzero(lab)
    d = (ys-CY//F)**2 + (xs-CX//F)**2
    comp = lab[ys[d.argmin()], xs[d.argmin()]]
face = (lab == comp)
print(f"surface de la face : {face.sum()*F*F/1e6:.1f} Mpx "
      f"({100*face.sum()/face.size:.0f} % de l'image)")

# rayon exterieur par angle
NA = 1440
ang = np.radians(np.linspace(-180, 180, NA, endpoint=False))
rad = np.arange(20, 3600, 4.0)
outer = np.zeros(NA)
for i, a in enumerate(ang):
    xs = ((CX + rad*np.cos(a))/F).astype(int)
    ys = ((CY + rad*np.sin(a))/F).astype(int)
    ok = (xs >= 0) & (xs < face.shape[1]) & (ys >= 0) & (ys < face.shape[0])
    v = np.zeros(len(rad), bool); v[ok] = face[ys[ok], xs[ok]]
    # premier trou d'au moins 60 px consecutifs
    k = 0
    while k < len(rad)-15 and v[k:k+15].all(): k += 1
    outer[i] = rad[k]
outer = ndi.median_filter(outer, 25, mode="wrap")
np.save(os.path.join(WORK, "outer_angle.npy"), outer)
np.save(os.path.join(WORK, "face_mask.npy"), face)

d = np.degrees(ang)
for a0 in (-100, -80, -65, -50, -38, -26, -10):
    print(f"  angle {a0:>4} deg : bord a {outer[np.argmin(np.abs(d-a0))]:>6.0f} px")

# controle visuel
im = Image.open(os.path.join(PROJ, "sample", "DSC03721.JPG")).convert("RGB")
ov = np.asarray(im).copy()
big = np.repeat(np.repeat(face, F, 0), F, 1)[:ov.shape[0], :ov.shape[1]]
ov[..., 1] = np.where(big, np.minimum(255, ov[..., 1].astype(int)+55), ov[..., 1])
im2 = Image.fromarray(ov); dr = ImageDraw.Draw(im2)
pts = [(CX + outer[i]*np.cos(ang[i]), CY + outer[i]*np.sin(ang[i])) for i in range(NA)]
dr.line(pts + [pts[0]], fill=(255, 40, 40), width=9)
dr.ellipse([CX-25, CY-25, CX+25, CY+25], outline=(0, 120, 255), width=10)
sc = .24
im2.resize((int(im2.width*sc), int(im2.height*sc)), Image.LANCZOS)\
   .save(os.path.join(DIAG, "masque_face.jpg"), quality=92)
print("-> diagnostic/masque_face.jpg")
