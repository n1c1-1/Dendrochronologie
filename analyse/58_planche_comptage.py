"""Planche de comptage : ruban radial deroule, 1:1, avec echelle en mm.
L'objectif est qu'un oeil humain compte les cernes -> calibre le detecteur.
"""
import os, json
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, map_coordinates
from skimage.exposure import equalize_adapthist

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3")
OUT = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)
G = np.load(os.path.join(WORK, "gray_best.npy"))
PXMM = 30.0
CX, CY = 3825.0, 4658.0

def font(sz):
    for p in (r"C:\Windows\Fonts\arialbd.ttf", r"C:\Windows\Fonts\segoeuib.ttf"):
        if os.path.exists(p):
            try: return ImageFont.truetype(p, sz)
            except Exception: pass
    return ImageFont.load_default()

def planche(ang, rmax, nom):
    HW = 110
    r = np.arange(150.0, rmax, 1.0)
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    off = np.arange(-HW, HW+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="nearest").T
    # contraste doux : passe-haut modere + etirement, sans CLAHE (qui amplifie le bruit)
    V = V - gaussian_filter(V, 90.0)
    V = gaussian_filter(V, 1.6)
    lo, hi = np.percentile(V, [1.5, 98.5])
    V = np.clip((V - lo) / (hi - lo), 0, 1)

    SEG = 700; MAG = 2
    rows = int(np.ceil(V.shape[1]/SEG))
    Hs, GAP, LAB = V.shape[0]*MAG, 46, 34
    canvas = np.ones(((Hs+GAP+LAB)*rows + 30, SEG*MAG))
    for k in range(rows):
        a, b = k*SEG, min((k+1)*SEG, V.shape[1])
        tile = np.repeat(np.repeat(V[:, a:b], MAG, 0), MAG, 1)
        y0 = k*(Hs+GAP+LAB) + LAB
        canvas[y0:y0+tile.shape[0], :tile.shape[1]] = tile
    im = Image.fromarray((np.clip(canvas, 0, 1)*255).astype(np.uint8)).convert("RGB")
    d = ImageDraw.Draw(im); f1, f2 = font(26), font(20)
    for k in range(rows):
        y0 = k*(Hs+GAP+LAB) + LAB
        r0 = 150 + k*SEG
        # graduation tous les 5 mm, trait long tous les 10 mm
        mm0 = int(np.ceil(r0/PXMM))
        for mm in range(mm0, int((r0+SEG)/PXMM)+1):
            x = (mm*PXMM - r0)*MAG
            if x < 0 or x >= SEG*MAG: continue
            big = (mm % 10 == 0)
            if mm % 5 or big:
                d.line([x, y0-10, x, y0-(26 if big else 16)], fill=(200, 0, 0), width=3 if big else 2)
            if big:
                d.text((x+4, y0-LAB+2), f"{mm} mm", fill=(200, 0, 0), font=f2)
        d.text((6, y0+Hs+6), f"rayon {r0}-{min(r0+SEG, int(rmax))} px "
                             f"({r0/PXMM:.0f}-{min(r0+SEG, rmax)/PXMM:.0f} mm)",
               fill=(0, 90, 200), font=f1)
    p = os.path.join(OUT, nom)
    im.save(p, quality=95)
    print(f"-> {nom}  ({im.width}x{im.height} px, {rmax/PXMM:.0f} mm de rayon)")

planche(-140.0, 4300.0, "planche_comptage_A_-140deg.png")
planche(-55.0, 4600.0, "planche_comptage_B_-55deg.png")
print(f"\nechelle : {PXMM:.0f} px/mm | moelle ({CX:.0f},{CY:.0f})")
print("Les graduations rouges sont tous les 5 mm (trait long + chiffre tous les 10 mm).")

