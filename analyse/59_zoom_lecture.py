"""Zoom fort sur la zone la mieux conservee, pour lecture a l'oeil."""
import os
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter, map_coordinates

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail3"); OUT = os.path.join(PROJ, "livrables")
G = np.load(os.path.join(WORK, "gray_best.npy"))
PXMM = 30.0
CX, CY = 3825.0, 4658.0

def font(sz):
    for p in (r"C:\Windows\Fonts\arialbd.ttf",):
        if os.path.exists(p):
            try: return ImageFont.truetype(p, sz)
            except Exception: pass
    return ImageFont.load_default()

def zoom(ang, mm0, mm1, nom, hw=150, mag=3):
    r = np.arange(mm0*PXMM, mm1*PXMM, 1.0)
    t = np.radians(ang); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
    off = np.arange(-hw, hw+1, 1.0)
    X = CX + r[:, None]*u[0] + off[None, :]*n[0]
    Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
    V = map_coordinates(G, [Y, X], order=1, mode="nearest").T
    V = V - gaussian_filter(V, 60.0)
    V = gaussian_filter(V, 1.2)
    lo, hi = np.percentile(V, [1, 99])
    V = np.clip((V-lo)/(hi-lo), 0, 1)

    SEG = int(12*PXMM)                       # 12 mm par ligne
    rows = int(np.ceil(V.shape[1]/SEG))
    Hs = V.shape[0]*mag; LAB = 46; GAP = 34
    canvas = np.ones(((Hs+LAB+GAP)*rows+20, SEG*mag))
    for k in range(rows):
        a, b = k*SEG, min((k+1)*SEG, V.shape[1])
        tile = np.repeat(np.repeat(V[:, a:b], mag, 0), mag, 1)
        y0 = k*(Hs+LAB+GAP)+LAB
        canvas[y0:y0+tile.shape[0], :tile.shape[1]] = tile
    im = Image.fromarray((np.clip(canvas, 0, 1)*255).astype(np.uint8)).convert("RGB")
    d = ImageDraw.Draw(im); f = font(30)
    for k in range(rows):
        y0 = k*(Hs+LAB+GAP)+LAB
        m0 = mm0 + k*SEG/PXMM
        for i in range(0, 13):
            mm = m0+i
            x = i*PXMM*mag
            if x >= SEG*mag: continue
            d.line([x, y0-8, x, y0-30], fill=(220, 0, 0), width=3)
            d.text((x+5, y0-LAB+4), f"{mm:.0f}", fill=(220, 0, 0), font=f)
        d.text((6, y0+Hs+4), f"{m0:.0f} a {m0+12:.0f} mm depuis la moelle",
               fill=(0, 90, 200), font=f)
    p = os.path.join(OUT, nom); im.save(p, quality=96)
    print(f"-> {nom} : {im.width}x{im.height}, {mm1-mm0} mm, 1 mm = {PXMM*mag:.0f} px")

zoom(-140.0, 6, 42, "zoom_A_-140deg_6-42mm.png")
zoom(-55.0, 6, 42, "zoom_B_-55deg_6-42mm.png")
