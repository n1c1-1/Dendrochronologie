"""Regarder le ruban radial a l'echelle 1:1, sans distorsion d'aspect,
avec egalisation locale du contraste. Les cernes sont-ils visibles ?"""
import os, json
import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates
from skimage.exposure import equalize_adapthist

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail"); DIAG = os.path.join(PROJ, "diagnostic")
G = np.load(os.path.join(WORK, "gray.npy"))
J = json.load(open(os.path.join(WORK, "pith.json")))
CX, CY = J["cx"], J["cy"]

ANG   = -50.0
HW    = 130          # ruban plus large pour bien voir
R0, R1 = 200.0, 3300.0
SEG   = 520          # longueur d'un segment affiche
MAG   = 2            # agrandissement

t = np.radians(ANG); u = np.array([np.cos(t), np.sin(t)]); n = np.array([-u[1], u[0]])
r = np.arange(R0, R1, 1.0); off = np.arange(-HW, HW+1, 1.0)
X = CX + r[:, None]*u[0] + off[None, :]*n[0]
Y = CY + r[:, None]*u[1] + off[None, :]*n[1]
V = map_coordinates(G, [Y, X], order=1, mode="constant", cval=0.0)
V = V.T                                     # (across, radius)
print("ruban :", V.shape)

# egalisation locale de contraste
Ve = equalize_adapthist(np.clip(V, 0, 1), kernel_size=(80, 160), clip_limit=0.02)

rows = int(np.ceil(V.shape[1]/SEG))
H = V.shape[0]
GAP = 22
canvas = np.ones(((H*MAG+GAP)*rows, SEG*MAG))
for k in range(rows):
    a, b = k*SEG, min((k+1)*SEG, V.shape[1])
    tile = Ve[:, a:b]
    tile = np.repeat(np.repeat(tile, MAG, 0), MAG, 1)
    canvas[k*(H*MAG+GAP):k*(H*MAG+GAP)+tile.shape[0], :tile.shape[1]] = tile
img = Image.fromarray((np.clip(canvas, 0, 1)*255).astype(np.uint8))

# reperes tous les 100 px de rayon
from PIL import ImageDraw, ImageFont
d = ImageDraw.Draw(img)
try: f = ImageFont.truetype(r"C:\Windows\Fonts\arialbd.ttf", 26)
except Exception: f = ImageFont.load_default()
for k in range(rows):
    y0 = k*(H*MAG+GAP)
    for rr in range(0, SEG, 100):
        x = rr*MAG
        d.line([x, y0, x, y0+14], fill=0, width=3)
        d.text((x+5, y0+2), str(int(R0)+k*SEG+rr), fill=0, font=f)
img.save(os.path.join(DIAG, f"regarder_{int(-ANG)}deg.png"))
print(f"-> diagnostic/regarder_{int(-ANG)}deg.png  ({img.width}x{img.height})")
