"""GUI d'edition des cernes — poutre 3, rayon poncé.

Lancement :  python analyse\\71_gui_cernes.py

Tout se pilote aux boutons. A la souris, dans l'image :
    clic gauche sur un cerne  -> le saisir et le deplacer
    clic gauche dans le vide  -> ajouter un cerne
    clic droit sur un cerne   -> le supprimer
    molette                   -> zoom horizontal
"""
import os, json, shutil, time
import numpy as np
import tkinter as tk
from tkinter import ttk
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from scipy.ndimage import gaussian_filter, gaussian_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4")
OUT = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)
SAVE = os.path.join(WORK, "cernes_manuels.json")
PREF = os.path.join(WORK, "vue.json")          # memorise la ligne de reference

D = np.load(os.path.join(WORK, "rayon_couleur.npz"))
NOMS = ["Reference", "Ecl. 1", "Ecl. 2", "Ecl. 3"]
IMGS = [D[k].astype(np.float32)/255.0 for k in ("img", "img1", "img2", "img3")]
GRIS = [x.mean(axis=2) for x in IMGS]
CM = D["cm"]; PROF = D["profil"]; PRE = D["pre"]
PXCM = float(D["px_par_cm"]); PASV = float(D["pas_vertical"])
L0 = int(D["ligne0"]); NY, NX = GRIS[0].shape
MMR = PASV/(PXCM/10.0)                          # mm de bois par rangee
YTOP = (0-L0)*MMR; YBOT = (NY-1-L0)*MMR         # bornes verticales, en mm

tex = gaussian_filter1d(np.std(GRIS[0]-gaussian_filter(GRIS[0], (0, 30)), axis=0),
                        int(0.25*PXCM))
seuil = 0.45*float(np.median(tex[:int(3*PXCM)]))
k = NX-1; wv = int(0.3*PXCM)
while k > int(2*PXCM) and (tex[max(0, k-wv):k] < seuil).all(): k -= 1
FIN = float(CM[k])

if os.path.exists(SAVE):
    rings = sorted(float(x) for x in json.load(open(SAVE))["positions_cm"])
    origine = f"reprise de votre sauvegarde ({len(rings)} cernes)"
else:
    rings = sorted(float(CM[i]) for i in PRE if CM[i] <= FIN+0.05)
    origine = f"pre-detection ({len(rings)} cernes)"

# yref = position VERTICALE de la ligne de reference, en mm. Reglable : c'est a
# vous de la poser sur le centre de l'arbre.
yref = 0.0
if os.path.exists(PREF):
    try: yref = float(json.load(open(PREF)).get("yref", 0.0))
    except Exception: yref = 0.0

undo = []
DEF = dict(x0=float(CM[0]), win=2.0, demi=6.0, gamma=1.0)
st = dict(DEF); st.update(src=0, nb=False, drag=None, pan=None)

# --------------------------------------------------------------- disposition
root = tk.Tk()
root.title("Cernes — poutre 3 (rayon poncé)")
root.geometry("1500x900"); root.minsize(1000, 620)
# le canvas prend la place restante ; les barres gardent TOUJOURS la leur
root.grid_rowconfigure(0, weight=1)
root.grid_columnconfigure(0, weight=1)

cadre_img = tk.Frame(root); cadre_img.grid(row=0, column=0, sticky="nsew")
cadre_sld = tk.Frame(root); cadre_sld.grid(row=1, column=0, sticky="ew", padx=8)
cadre_bt1 = tk.Frame(root); cadre_bt1.grid(row=2, column=0, sticky="w", padx=6)
cadre_bt2 = tk.Frame(root); cadre_bt2.grid(row=3, column=0, sticky="w", padx=6)
lbl = tk.Label(root, text="", anchor="w", font=("Segoe UI", 9, "bold"),
               justify="left")
lbl.grid(row=4, column=0, sticky="ew", padx=8, pady=(2, 6))

fig = plt.Figure(figsize=(14, 6), dpi=100)
axI = fig.add_axes([0.05, 0.33, 0.935, 0.62])
axP = fig.add_axes([0.05, 0.09, 0.935, 0.21], sharex=axI)
canvas = FigureCanvasTkAgg(fig, master=cadre_img)
canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

def image(i):
    img = GRIS[i] if st["nb"] else IMGS[i]
    return np.clip((np.clip(img, 0, 1)-0.5)*st["gamma"]+0.5, 0, 1)

im = axI.imshow(image(0), aspect="auto", cmap="gray",
                extent=[CM[0], CM[-1], YBOT, YTOP],
                interpolation="bilinear", vmin=0, vmax=1)
axI.set_ylabel("mm", fontsize=9)
ligne_ref = axI.axhline(yref, color="#00e5ff", lw=1.8, alpha=.95)
axP.plot(CM, PROF, lw=.8, color="#2a4d7a")
axP.axhline(0, color="k", lw=.4); axP.grid(alpha=.3)
axP.set_xlabel("distance depuis la moelle (cm)", fontsize=9)
for a in (axI, axP):
    a.axvline(FIN, color="#0a84ff", lw=2, ls="--")

vI, vP, lab = [], [], []

def couleur(i):
    if i == 0: return "#ff3b30", 1.1
    w = (rings[i]-rings[i-1])*10
    if w < 0.4 or w > 3.2: return "#ff2bd6", 2.0
    if (i+1) % 10 == 0: return "#ffd60a", 2.0
    return "#ff3b30", 1.1

def redraw():
    global vI, vP, lab
    for o in vI+vP+lab: o.remove()
    vI, vP, lab = [], [], []
    for i, r in enumerate(rings):
        c, lw = couleur(i)
        vI.append(axI.axvline(r, color=c, lw=lw, alpha=.95))
        vP.append(axP.axvline(r, color=c, lw=lw, alpha=.55))
        if (i+1) % 10 == 0:
            lab.append(axI.text(r, yref-st["demi"]*0.82, str(i+1), color="#ffd60a",
                                fontsize=9, ha="center", fontweight="bold"))
    statut(); canvas.draw_idle()

def statut(msg=None):
    if msg is None:
        if len(rings) > 1:
            d = np.diff(rings)*10
            ns = int(((d < 0.4) | (d > 3.2)).sum())
            msg = (f"{len(rings)} cernes  |  moy {d.mean():.2f} mm "
                   f"(min {d.min():.2f} / max {d.max():.2f})  |  {ns} suspect(s) en rose"
                   f"  |  bois 0-{FIN:.2f} cm  |  image : {NOMS[st['src']]}"
                   f"{' N&B' if st['nb'] else ''}"
                   f"  |  ligne de reference a {yref:+.2f} mm  |  bande +/-{st['demi']:.1f} mm")
        else:
            msg = f"{len(rings)} cerne(s)"
    lbl.config(text=msg)

def vue(maj=True):
    st["x0"] = float(np.clip(st["x0"], CM[0], CM[-1]-st["win"]))
    axI.set_xlim(st["x0"], st["x0"]+st["win"])
    st["demi"] = float(np.clip(st["demi"], 0.3, max(abs(YTOP), abs(YBOT))))
    axI.set_ylim(yref+st["demi"], yref-st["demi"])   # centre sur la ligne
    ligne_ref.set_ydata([yref, yref])
    if maj: sld.set(st["x0"])
    statut(); canvas.draw_idle()

# ------------------------------------------------------------------- souris
def near(x):
    if not rings: return None
    a = np.abs(np.array(rings)-x); i = int(a.argmin())
    return i if a[i] <= st["win"]*0.012 else None

def on_press(ev):
    if ev.inaxes not in (axI, axP) or ev.xdata is None: return
    if ev.button == 2: st["pan"] = (ev.x, st["x0"]); return
    i = near(ev.xdata)
    if ev.button == 3:
        if i is not None: undo.append(list(rings)); rings.pop(i); redraw()
        return
    if ev.button == 1:
        undo.append(list(rings))
        if i is None:
            rings.append(float(ev.xdata)); rings.sort()
            i = rings.index(float(ev.xdata)); redraw()
        st["drag"] = i

def on_motion(ev):
    if st["pan"] is not None and ev.x is not None:
        x0px, base = st["pan"]
        st["x0"] = base-(ev.x-x0px)*st["win"]/axI.get_window_extent().width
        vue(); return
    if st["drag"] is None or ev.xdata is None: return
    i = st["drag"]; rings[i] = float(np.clip(ev.xdata, CM[0], CM[-1]))
    vI[i].set_xdata([rings[i]]*2); vP[i].set_xdata([rings[i]]*2)
    canvas.draw_idle()

def on_release(ev):
    st["pan"] = None
    if st["drag"] is not None:
        st["drag"] = None; rings.sort(); redraw()

def on_scroll(ev):
    if ev.xdata is None: return
    f = 0.8 if ev.button == "up" else 1.25
    st["win"] = float(np.clip(st["win"]*f, 0.15, CM[-1]-CM[0]))
    st["x0"] = ev.xdata-st["win"]/2; vue()

for nm, fn in (("button_press_event", on_press), ("motion_notify_event", on_motion),
               ("button_release_event", on_release), ("scroll_event", on_scroll)):
    canvas.mpl_connect(nm, fn)

# ------------------------------------------------------------------ actions
def pan(f): st["x0"] += st["win"]*f; vue()
def zoom(f): st["win"] = float(np.clip(st["win"]*f, 0.15, CM[-1]-CM[0])); vue()
def bande(f): st["demi"] *= f; vue(); redraw()
def bouge_ligne(dmm):
    global yref
    yref = float(np.clip(yref+dmm, YTOP, YBOT)); vue(); redraw()
    json.dump({"yref": yref}, open(PREF, "w"))
def contraste(f):
    st["gamma"] = float(np.clip(st["gamma"]*f, 0.4, 6.0))
    im.set_data(image(st["src"])); canvas.draw_idle()
def source(i):
    st["src"] = i; im.set_data(image(i)); statut(); canvas.draw_idle()
def nb():
    st["nb"] = not st["nb"]; im.set_data(image(st["src"])); statut(); canvas.draw_idle()
def reinit(): st.update(DEF); im.set_data(image(st["src"])); vue(); redraw()
def annuler():
    if undo: rings[:] = undo.pop(); redraw()

def enregistrer():
    if os.path.exists(SAVE):
        b = os.path.join(WORK, "sauvegardes"); os.makedirs(b, exist_ok=True)
        shutil.copy2(SAVE, os.path.join(b, f"cernes_{time.strftime('%Y%m%d_%H%M%S')}.json"))
    p1 = os.path.join(OUT, "cernes_poutre3.csv")
    with open(p1, "w", encoding="utf-8") as f:
        f.write("n,position_cm,largeur_mm\n")
        for i, r in enumerate(rings):
            w = "" if i == 0 else f"{(r-rings[i-1])*10:.3f}"
            f.write(f"{i+1},{r:.4f},{w}\n")
    json.dump({"px_par_cm": PXCM, "fin_bois_cm": FIN, "positions_cm": rings,
               "largeurs_mm": (np.diff(rings)*10).tolist()}, open(SAVE, "w"), indent=1)
    statut(f"ENREGISTRE : {len(rings)} cernes -> livrables/cernes_poutre3.csv "
           f"(version precedente dans travail4/sauvegardes/)")

def suspect():
    if len(rings) < 2: return
    d = np.diff(rings)*10
    idx = np.flatnonzero((d < 0.4) | (d > 3.2))
    if not len(idx): statut("aucun ecart suspect"); return
    ap = [i for i in idx if rings[i+1] > st["x0"]+st["win"]*0.6]
    i = ap[0] if ap else idx[0]
    st["x0"] = rings[i+1]-st["win"]/2; vue()

# ------------------------------------------------------------------ boutons
def grp(parent, titre):
    f = ttk.LabelFrame(parent, text=titre)
    f.pack(side=tk.LEFT, padx=4, pady=1); return f
def bt(p, txt, cmd, w):
    tk.Button(p, text=txt, command=cmd, width=w, font=("Segoe UI", 8),
              padx=1, pady=0).pack(side=tk.LEFT, padx=1)

g = grp(cadre_bt1, "Deplacement horizontal")
for t, f in (("<<", -0.9), ("<", -0.25), (">", 0.25), (">>", 0.9)):
    bt(g, t, lambda f=f: pan(f), 3)
g = grp(cadre_bt1, "Zoom horiz.")
bt(g, "+", lambda: zoom(0.7), 3); bt(g, "-", lambda: zoom(1/0.7), 3)
g = grp(cadre_bt1, "Image")
for i, n in enumerate(NOMS): bt(g, n, lambda i=i: source(i), 8)
bt(g, "N&B", nb, 4)
g = grp(cadre_bt1, "Contraste")
bt(g, "+", lambda: contraste(1.25), 3); bt(g, "-", lambda: contraste(1/1.25), 3)

g = grp(cadre_bt2, "Hauteur de bande visible")
bt(g, "Plus haute", lambda: bande(1.4), 10)
bt(g, "Moins haute", lambda: bande(1/1.4), 11)
g = grp(cadre_bt2, "LIGNE DE REFERENCE (placez-la sur le centre)")
bt(g, "Monter ^^", lambda: bouge_ligne(-1.0), 9)
bt(g, "Monter ^", lambda: bouge_ligne(-0.2), 9)
bt(g, "Descendre v", lambda: bouge_ligne(0.2), 11)
bt(g, "Descendre vv", lambda: bouge_ligne(1.0), 12)
bt(g, "Recentrer", lambda: bouge_ligne(-yref), 9)
g = grp(cadre_bt2, "Vue")
bt(g, "Initiale", reinit, 8); bt(g, "Suspect suivant", suspect, 13)
g = grp(cadre_bt2, "Cernes")
bt(g, "Annuler", annuler, 8)
tk.Button(g, text="ENREGISTRER", command=enregistrer, width=12, bg="#c9e7c9",
          font=("Segoe UI", 8, "bold")).pack(side=tk.LEFT, padx=2)

tk.Label(cadre_sld, text="position :", font=("Segoe UI", 8)).pack(side=tk.LEFT)
sld = tk.Scale(cadre_sld, from_=float(CM[0]), to=float(CM[-1]), resolution=0.01,
               orient=tk.HORIZONTAL, showvalue=False)
sld.pack(side=tk.LEFT, fill=tk.X, expand=True)
def on_sld(v):
    if abs(float(v)-st["x0"]) > 1e-6:
        st["x0"] = float(v); vue(maj=False)
sld.config(command=on_sld)

print(f"{origine} | {PXCM:.1f} px/cm | bois 0 a {FIN:.2f} cm | "
      f"bande disponible {YTOP:.1f} a {YBOT:.1f} mm | ligne a {yref:+.2f} mm")
redraw(); vue()
if __name__ == "__main__":
    root.mainloop()
