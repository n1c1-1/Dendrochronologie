"""Carte de probabilite brute du U-Net, sans post-traitement."""
import os
import sys, os
import numpy as np
from PIL import Image
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(D, "deepcstrd-main"))
sys.path.insert(0, os.path.join(D, "cstrd-main"))
sys.path.insert(0, os.path.join(D, "uruDendro-main"))
from deep_cstrd.model import RingSegmentationModel

IMGS = {
    "poutre (mon bois)": os.path.join(D, "deepcstrd-main", "input", "poutre2.png"),
    "F02c (leur test)":  os.path.join(D, "deepcstrd-main", "input", "urudendro", "F02c.png"),
}
MODELS = {
    "gleditsia": "256_gleditsia_1504.pth",
    "all":       "0_all_1504.pth",
    "pinus":     "256_pinus_v1_1504.pth",
}

fig, axes = plt.subplots(len(IMGS), len(MODELS)+1, figsize=(5*(len(MODELS)+1), 5*len(IMGS)))
for i, (iname, ipath) in enumerate(IMGS.items()):
    im = np.array(Image.open(ipath).convert("RGB"))
    if max(im.shape[:2]) > 1500:
        s = 1500/max(im.shape[:2])
        im = np.array(Image.fromarray(im).resize(
            (int(im.shape[1]*s), int(im.shape[0]*s)), Image.LANCZOS))
    axes[i, 0].imshow(im); axes[i, 0].set_title(iname, fontweight="bold")
    axes[i, 0].axis("off")
    for j, (mname, w) in enumerate(MODELS.items()):
        wp = os.path.join(D, "deepcstrd-main", "models", "deep_cstrd", w)
        model = RingSegmentationModel(wp, encoder="resnet18", tile_size=256)
        pred = model.forward(im, output_dir=None, batch_size=1, sigmoid=True)
        p = np.asarray(pred, dtype=float)
        if p.ndim == 3: p = p[..., 0] if p.shape[-1] <= 4 else p[0]
        axes[i, j+1].imshow(p, cmap="magma", vmin=0, vmax=max(p.max(), 1e-6))
        axes[i, j+1].set_title(f"{mname}\nmax={p.max():.3f}  moy={p.mean():.4f}\n"
                               f">0.5 : {100*(p>0.5).mean():.2f} %  "
                               f">0.1 : {100*(p>0.1).mean():.2f} %")
        axes[i, j+1].axis("off")
        print(f"{iname:<20} {mname:<10} max={p.max():.4f} moy={p.mean():.5f} "
              f"frac>0.5={100*(p>0.5).mean():.3f}% frac>0.1={100*(p>0.1).mean():.3f}%")
plt.tight_layout()
out = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "diagnostic", "unet_prediction.png")
plt.savefig(out, dpi=100)
print("->", out)
