# -*- coding: utf-8 -*-
"""GUI cernes — multi-jeux d'images.

Lancement :  python analyse\\74_gui.py

ÉTAPE 0  choisir un jeu d'images (ou en préparer un nouveau depuis un
         dossier de photos), puis reprendre un travail ou en créer un.
ÉTAPE 1  vue d'ensemble : deux clics pour le centre et le bout du rayon.
         Bouton « Calibrer l'échelle » si elle n'est pas encore connue.
ÉTAPE 2  le rayon déroulé, auto-détection puis correction à la souris.
"""
import os, sys, json, shutil, time, glob, traceback, threading, queue
import numpy as np
import tkinter as tk
from tkinter import ttk, filedialog, simpledialog, messagebox
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendro as DD
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.patches import FancyBboxPatch, Circle
from scipy.ndimage import (gaussian_filter, gaussian_filter1d, map_coordinates,
                           uniform_filter1d, shift as ndshift)
from scipy.signal import find_peaks

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(PROJ, "travail4")
JEUX = os.path.join(BASE, "jeux"); os.makedirs(JEUX, exist_ok=True)
REG = os.path.join(BASE, "jeux.json")
OUT = os.path.join(PROJ, "livrables"); os.makedirs(OUT, exist_ok=True)

DEMI_PX, PAS_V = 500.0, 2.0

# ===================================================================
#  registre des jeux d'images
# ===================================================================
def lire_registre():
    r = {}
    if os.path.exists(REG):
        try: r = json.load(open(REG, encoding="utf-8"))
        except Exception: r = {}
    # le jeu historique (poutre 3) vit directement dans travail4
    if os.path.exists(os.path.join(BASE, "images.npy")) and "poutre3" not in r:
        r["poutre3"] = BASE
    return {k: v for k, v in r.items()
            if os.path.exists(os.path.join(v, "images.npy"))}

def ecrire_registre(r):
    json.dump(r, open(REG, "w", encoding="utf-8"), indent=1, ensure_ascii=False)

# ===================================================================
#  préparation d'un nouveau dossier d'images
# ===================================================================
def developper(path):
    """rend une image RVB uint8, depuis un RAW ou un JPEG"""
    if path.lower().endswith((".arw", ".cr2", ".nef", ".dng", ".raf", ".orf")):
        import rawpy
        with rawpy.imread(path) as raw:
            return raw.postprocess(output_bps=8, use_camera_wb=True,
                                   no_auto_bright=True, gamma=(2.222, 4.5))
    from PIL import Image
    return np.asarray(Image.open(path).convert("RGB"))

def lister_images(src):
    exts = (".arw", ".cr2", ".nef", ".dng", ".raf", ".orf")
    f = sorted(x for x in glob.glob(os.path.join(src, "*"))
               if x.lower().endswith(exts))
    if not f:
        f = sorted(x for x in glob.glob(os.path.join(src, "*"))
                   if x.lower().endswith((".jpg", ".jpeg", ".png", ".tif", ".tiff")))
    return f[:5]

def vignettes_fichiers(fichiers, dire=None, taille=(190, 127)):
    """petites images des photos, pour que le choix des vues se fasse à l'œil.
    Aucune détection : c'est vous qui désignez la règle et la fusion."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    out = []
    for k, f in enumerate(fichiers):
        if dire: dire(f"lecture de l'image {k+1}/{len(fichiers)} "
                      f"({os.path.basename(f)})...")
        try:
            jp = os.path.splitext(f)[0] + ".JPG"
            s = jp if os.path.exists(jp) else f
            if s.lower().endswith((".jpg", ".jpeg", ".png", ".tif", ".tiff")):
                im = Image.open(s)
                try: im.draft("RGB", (im.size[0]//12, im.size[1]//12))
                except Exception: pass
                out.append(im.convert("RGB").resize(taille))
            else:
                a = developper(f)[::16, ::16]
                out.append(Image.fromarray(a).resize(taille))
        except Exception:
            out.append(None)
    return out

def vignettes_pile(pile, taille=(190, 127)):
    """mêmes vignettes, mais depuis un jeu déjà préparé"""
    from PIL import Image
    r = max(1, max(pile.shape[1:3])//400)
    return [Image.fromarray(np.asarray(pile[k, ::r, ::r], np.uint8)).resize(taille)
            for k in range(pile.shape[0])]

def dialogue_vues(noms, fusion, echelle, vignettes=None):
    """choix libre : quelles vues entrent dans la fusion, et laquelle sert
    à l'échelle. Renvoie {'fusion': [...], 'echelle': i|None} ou None."""
    d = tk.Toplevel(root); d.title("Vues à utiliser"); d.transient(root)
    d.resizable(False, False)
    tk.Label(d, justify="left", font=("Segoe UI", 9),
             text="Cochez les vues à FUSIONNER (colonne de gauche) et désignez\n"
                  "celle qui sert à mesurer l'ÉCHELLE (colonne de droite).\n\n"
                  "Une vue à la règle est à exclure de la fusion : son réglet\n"
                  "très contrasté vient se plaquer sur le bois."
             ).pack(anchor="w", padx=14, pady=(12, 6))
    t = tk.Frame(d, padx=18); t.pack(anchor="w")
    for j, (txt, w) in enumerate((("fusion", 7), ("échelle", 8))):
        tk.Label(t, text=txt, font=("Segoe UI", 8, "bold"), fg="#555",
                 width=w).grid(row=0, column=j, sticky="w")
    vf = [tk.BooleanVar(value=(i in fusion)) for i in range(len(noms))]
    ve = tk.IntVar(value=echelle if echelle is not None else -1)
    d.images = []                            # sinon Tk les collecte aussitôt
    for i, n in enumerate(noms):
        tk.Checkbutton(t, variable=vf[i]).grid(row=i+1, column=0)
        tk.Radiobutton(t, variable=ve, value=i).grid(row=i+1, column=1)
        if vignettes is not None and i < len(vignettes) and vignettes[i] is not None:
            try:
                from PIL import ImageTk
                ph = ImageTk.PhotoImage(vignettes[i])
                d.images.append(ph)
                tk.Label(t, image=ph, bd=1, relief="solid").grid(
                    row=i+1, column=2, padx=(6, 6), pady=2)
            except Exception:
                pass
        tk.Label(t, text=n, font=("Segoe UI", 9), anchor="w").grid(
            row=i+1, column=3, sticky="w", padx=(4, 0))
    r_ = len(noms)+1
    tk.Radiobutton(t, variable=ve, value=-1).grid(row=r_, column=1)
    tk.Label(t, text="aucune vue dédiée à l'échelle", font=("Segoe UI", 9),
             fg="#555").grid(row=r_, column=3, sticky="w", padx=(4, 0))
    res = {"v": None}
    def ok():
        f = [i for i in range(len(noms)) if vf[i].get()]
        if not f:
            messagebox.showwarning("Fusion vide",
                                   "cochez au moins une vue à fusionner",
                                   parent=d); return
        res["v"] = {"fusion": f, "echelle": (None if ve.get() < 0 else ve.get())}
        d.destroy()
    b = tk.Frame(d, pady=12); b.pack()
    tk.Button(b, text="Valider", width=14, command=ok, bg="#c9e7c9",
              font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=5)
    tk.Button(b, text="Annuler", width=10, command=d.destroy).pack(side=tk.LEFT)

    # une modale doit être VISIBLE avant d'être verrouillée : sinon grab_set
    # lève une TclError et la fenêtre reste invisible, GUI figé
    d.protocol("WM_DELETE_WINDOW", d.destroy)
    d.update_idletasks()
    x = root.winfo_rootx()+max(0, (root.winfo_width()-d.winfo_reqwidth())//2)
    y = root.winfo_rooty()+max(0, (root.winfo_height()-d.winfo_reqheight())//3)
    d.geometry(f"+{max(0, x)}+{max(0, y)}")
    d.deiconify(); d.lift()
    try: d.wait_visibility()
    except tk.TclError: pass
    try: d.grab_set()
    except tk.TclError: pass
    d.focus_force()
    d.wait_window()
    return res["v"]

def fusionner(sm, s_hp, s_e, s_b, p=3.0):
    """fusion multi-éclairage sans couture : l'éclairage de fond est la
    moyenne des vues, le détail vient de la vue localement la plus nette.
    Un simple choix de la meilleure vue recollerait des éclairages
    incompatibles et donnerait une image en damier."""
    if sm.shape[0] == 1: return sm[0]
    base = np.array([gaussian_filter(x, (s_b, s_b, 0)) for x in sm])
    det = sm-base
    g = sm.mean(axis=3)
    hp = np.array([x-gaussian_filter(x, s_hp) for x in g])
    E = np.array([gaussian_filter(h*h, s_e) for h in hp])
    W = (E+1e-9)**p; W /= W.sum(axis=0, keepdims=True)
    return base.mean(axis=0)+(det*W[..., None]).sum(axis=0)

def calculer_apercu(dest, fusion):
    """(re)construit l'aperçu réduit à partir des seules vues fusionnées"""
    cal = json.load(open(os.path.join(dest, "calib.json")))
    S = np.load(os.path.join(dest, "images.npy"), mmap_mode="r")
    RD = cal["reduction"]
    f = [k for k in fusion if 0 <= k < S.shape[0]] or list(range(S.shape[0]))
    sm = np.stack([np.asarray(S[k, ::RD, ::RD], np.float32)/255. for k in f])
    ap = fusionner(sm, 5.0, 16.0, 40.0)
    lo, hi = np.percentile(ap, [1, 99])
    ap = np.clip((ap-lo)/(hi-lo), 0, 1)
    np.save(os.path.join(dest, "apercu.npy"), (ap*255).astype(np.uint8))
    cal["fusion"] = f
    json.dump(cal, open(os.path.join(dest, "calib.json"), "w"), indent=1)
    return ap

def preparer(src, dest, dire=print, fusion=None, echelle=None):
    """développe et recale les images ; l'aperçu ne fusionne que les vues
    retenues (une vue à la règle contaminerait le bois)"""
    os.makedirs(dest, exist_ok=True)
    raws = lister_images(src)
    if not raws:
        raise RuntimeError("aucune image trouvée dans ce dossier")
    dire(f"{len(raws)} image(s) : développement...")

    def gris(rgb):
        g = rgb[..., 0].astype(np.float32)/255.
        lo, hi = np.percentile(g, [0.5, 99.5])
        return np.clip((g-lo)/(hi-lo), 0, 1)

    ref = developper(raws[0]); H, W, _ = ref.shape
    gref = gris(ref)
    box = (slice(int(.2*H), int(.75*H)), slice(int(.25*W), int(.8*W)))
    pile = np.lib.format.open_memmap(os.path.join(dest, "images.npy"), mode="w+",
                                     dtype=np.uint8, shape=(len(raws), H, W, 3))
    pile[0] = ref; del ref
    from skimage.registration import phase_cross_correlation
    for k, f in enumerate(raws[1:], 1):
        dire(f"image {k+1}/{len(raws)} : développement et recalage...")
        rgb = developper(f)
        if rgb.shape[:2] != (H, W):
            raise RuntimeError("les images n'ont pas toutes la même taille")
        sh, _, _ = phase_cross_correlation(gref[box], gris(rgb)[box],
                                           upsample_factor=10)
        if np.abs(sh).max() > 0.1:
            for c in range(3):
                pile[k, ..., c] = np.clip(
                    ndshift(rgb[..., c].astype(np.float32), sh, order=1,
                            mode="nearest"), 0, 255).astype(np.uint8)
        else:
            pile[k] = rgb
        del rgb
    pile.flush(); del pile

    dire("fusion et aperçu...")
    RD = max(4, int(round(max(H, W)/1300)))
    if fusion is None: fusion = list(range(len(raws)))
    json.dump({"px_par_cm": None, "reduction": RD, "H": int(H), "W": int(W),
               "source": src, "fusion": list(fusion), "echelle": echelle,
               "fichiers": [os.path.basename(f) for f in raws]},
              open(os.path.join(dest, "calib.json"), "w"), indent=1)
    ap = calculer_apercu(dest, fusion)
    os.makedirs(os.path.join(dest, "projets"), exist_ok=True)
    dire(f"jeu prêt : {ap.shape[1]}x{ap.shape[0]} px d'aperçu, "
         f"{len(fusion)}/{len(raws)} vue(s) fusionnée(s)"
         + (f", échelle sur {os.path.basename(raws[echelle])}"
            if echelle is not None else ""))

# ===================================================================
#  fenêtre
# ===================================================================
root = tk.Tk()
root.title("Cernes — mesure et datation")
root.geometry("1500x900"); root.minsize(1120, 640)
root.grid_rowconfigure(0, weight=1); root.grid_columnconfigure(0, weight=1)
zone = tk.Frame(root); zone.grid(row=0, column=0, sticky="nsew")
bar1 = tk.Frame(root); bar1.grid(row=1, column=0, sticky="w", padx=6)
bar2 = tk.Frame(root); bar2.grid(row=2, column=0, sticky="ew", padx=8)
lbl = tk.Label(root, text="", anchor="w", font=("Segoe UI", 9, "bold"))
lbl.grid(row=3, column=0, sticky="ew", padx=8, pady=(2, 6))
fig = plt.Figure(figsize=(14, 6.2), dpi=100)
canvas = FigureCanvasTkAgg(fig, master=zone)
canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

E = {"phase": 0, "A": None, "B": None, "jeu": None, "cal": None}

def dire(t): lbl.config(text=t); root.update_idletasks()
def vider():
    for w in bar1.winfo_children(): w.destroy()
    for w in bar2.winfo_children(): w.destroy()
def grp(p, t):
    f = ttk.LabelFrame(p, text=t); f.pack(side=tk.LEFT, padx=4, pady=1); return f
def bt(p, t, c, w, **kw):
    kw.setdefault("font", ("Segoe UI", 8))
    b = tk.Button(p, text=t, command=c, width=w, **kw); b.pack(side=tk.LEFT, padx=1)
    return b

def dossier_jeu(): return E["jeu"][1]
def dossier_projets():
    d = os.path.join(dossier_jeu(), "projets"); os.makedirs(d, exist_ok=True); return d

def montrer_canvas():
    """les etapes 0 a 2 dessinent dans la figure ; l'etape 3 la remplace par
    un panneau de tableaux, il faut donc la remettre en place"""
    p = E.pop("panneau3", None)
    if p is not None:
        try: p.destroy()
        except Exception: pass
    w = canvas.get_tk_widget()
    if not w.winfo_ismapped(): w.pack(fill=tk.BOTH, expand=True)

def corpus():
    """referentiel charge une seule fois, a la demande"""
    if E.get("corpus") is None:
        dire("chargement du referentiel..."); root.update()
        E["corpus"] = DD.charger_corpus(silencieux=True)
    return E["corpus"]

def charger_jeu(nom, chemin):
    E["jeu"] = (nom, chemin)
    E["apercu"] = np.load(os.path.join(chemin, "apercu.npy"))
    E["pile"] = np.load(os.path.join(chemin, "images.npy"), mmap_mode="r")
    E["cal"] = json.load(open(os.path.join(chemin, "calib.json")))
    E["nv"] = E["pile"].shape[0]
    # un nouveau jeu repart toujours de sa fusion : sans cela on héritait
    # de la vue affichée pour le jeu précédent
    E["fondi"] = -1; E.pop("fond_avant", None)
    try:
        open(os.path.join(BASE, "dernier.txt"), "w", encoding="utf-8").write(nom)
    except Exception:
        pass

def pxcm():
    v = E["cal"].get("px_par_cm")
    return float(v) if v else None

# ------------------ vues du jeu : fusion et échelle ------------------
def noms_vues():
    f = E["cal"].get("fichiers") or []
    return [f[i] if i < len(f) else f"vue {i+1}" for i in range(E["nv"])]

def fusion_idx():
    f = [k for k in (E["cal"].get("fusion") or []) if 0 <= k < E["nv"]]
    return f or list(range(E["nv"]))

def idx_echelle():
    i = E["cal"].get("echelle")
    return i if (i is not None and 0 <= i < E["nv"]) else None

def apercu_vue(i):
    """une vue seule, réduite comme l'aperçu — mêmes coordonnées"""
    RD = E["cal"]["reduction"]
    a = np.asarray(E["pile"][i, ::RD, ::RD], np.float32)/255.
    lo, hi = np.percentile(a, [1, 99])
    return (np.clip((a-lo)/(hi-lo), 0, 1)*255).astype(np.uint8)

def choisir_vues(apres=None):
    """rejoue le choix des vues sur le jeu actif et refait l'aperçu"""
    if not E["jeu"]: dire("activez d'abord un jeu"); return
    ch = dialogue_vues(noms_vues(), fusion_idx(), idx_echelle(),
                       vignettes_pile(E["pile"]))
    if ch is None: return
    dire("recalcul de l'aperçu..."); root.update()
    E["cal"]["echelle"] = ch["echelle"]
    json.dump(E["cal"], open(os.path.join(dossier_jeu(), "calib.json"), "w"),
              indent=1)
    calculer_apercu(dossier_jeu(), ch["fusion"])
    E["cal"] = json.load(open(os.path.join(dossier_jeu(), "calib.json")))
    E["apercu"] = np.load(os.path.join(dossier_jeu(), "apercu.npy"))
    dire(f"aperçu refait à partir de {len(ch['fusion'])} vue(s) — "
         "revalidez le rayon pour recalculer le ruban")
    (apres or etape0)()

# ===================================================================
#  ÉTAPE 0 — jeu d'images et projets
# ===================================================================
def etape0():
    E["phase"] = 0
    montrer_canvas(); fig.clear(); vider()
    ax = fig.add_subplot(111); ax.axis("off")
    reg = lire_registre()
    t = "JEUX D'IMAGES\n\n"
    if reg:
        for n, c in reg.items():
            cal = {}
            try: cal = json.load(open(os.path.join(c, "calib.json")))
            except Exception: pass
            ech = cal.get("px_par_cm")
            np_ = len(glob.glob(os.path.join(c, "projets", "*.json")))
            t += (f"   {n}\n      {np_} travail(aux)   ·   échelle "
                  f"{f'{float(ech):.1f} px/cm' if ech else 'à calibrer'}\n\n")
    else:
        t += "   (aucun — préparez un dossier d'images)\n\n"
    t += "\nChoisissez un jeu, puis reprenez un travail ou démarrez un rayon."
    ax.text(.03, .97, t, va="top", ha="left", fontsize=11, family="monospace",
            transform=ax.transAxes)
    canvas.draw_idle()

    g = grp(bar1, "Jeu d'images")
    vj = tk.StringVar(value=(E["jeu"][0] if E["jeu"] else
                             (list(reg)[-1] if reg else "")))
    cbj = ttk.Combobox(g, textvariable=vj, width=22, state="readonly",
                       values=list(reg))
    cbj.pack(side=tk.LEFT, padx=3)

    def activer():
        n = vj.get()
        if not n: dire("aucun jeu disponible"); return
        dire(f"chargement de « {n} »...")
        charger_jeu(n, reg[n]); etape0()
        dire(f"jeu « {n} » actif" +
             ("" if pxcm() else "  —  échelle à calibrer (étape 1)"))
    bt(g, "Activer", activer, 9, bg="#cfe2f7")

    def nouveau_dossier():
        src = filedialog.askdirectory(title="Dossier contenant les photos")
        if not src: return
        fich = lister_images(src)
        if not fich:
            messagebox.showerror("Dossier vide", "aucune image exploitable"); return
        nom = simpledialog.askstring("Nom du jeu", "Nom à donner à ce jeu :",
                                     initialvalue=os.path.basename(src.rstrip("/\\")))
        if not nom: return
        nom = "".join(c for c in nom if c.isalnum() or c in "-_ ").strip() or "jeu"
        try:
            vig = vignettes_fichiers(fich, lambda t: (dire(t), root.update()))
            dire("désignez les vues dans la fenêtre..."); root.update()
            ch = dialogue_vues([os.path.basename(f) for f in fich],
                               list(range(len(fich))), None, vig)
        except Exception as ex:
            traceback.print_exc(); dire("")
            messagebox.showerror("Lecture des images impossible", str(ex)); return
        if ch is None:
            dire("préparation annulée"); return
        dest = os.path.join(JEUX, nom)
        try:
            preparer(src, dest, dire, ch["fusion"], ch["echelle"])
        except Exception as ex:
            traceback.print_exc(); dire("")
            messagebox.showerror("Préparation impossible", str(ex)); return
        r = lire_registre(); r[nom] = dest; ecrire_registre(r)
        charger_jeu(nom, dest); etape0()
        dire(f"jeu « {nom} » préparé et actif — pensez à calibrer l'échelle")
    bt(g, "Nouveau dossier d'images…", nouveau_dossier, 24, bg="#ffe0b2")

    if E["jeu"]:
        proj = []
        for f in sorted(glob.glob(os.path.join(dossier_projets(), "*.json"))):
            try: proj.append((os.path.basename(f)[:-5], json.load(open(f))))
            except Exception: pass
        g = grp(bar2, f"Travaux du jeu « {E['jeu'][0]} »")
        vp = tk.StringVar(value=proj[-1][0] if proj else "")
        ttk.Combobox(g, textvariable=vp, width=30, state="readonly",
                     values=[n for n, _ in proj]).pack(side=tk.LEFT, padx=3)

        def reprendre():
            n = vp.get()
            if not n: dire("aucun travail à reprendre"); return
            d = json.load(open(os.path.join(dossier_projets(), n+".json")))
            E["projet"] = n
            E["A"] = tuple(d["A_apercu"]) if d.get("A_apercu") else None
            E["B"] = tuple(d["B_apercu"]) if d.get("B_apercu") else None
            if not (E["A"] and E["B"]):
                dire("ce travail ne contient pas le rayon"); return
            dire(f"chargement de « {n} »..."); root.update()
            extraire()
            E["rings"] = [float(x) for x in d["positions_cm"]]
            E["doubt"] = [bool(x) for x in d.get("douteux", [])]
            if len(E["doubt"]) != len(E["rings"]):
                E["doubt"] = [False]*len(E["rings"])
            etape2(); redraw()
        bt(g, "Reprendre  →", reprendre, 13, bg="#cfe2f7",
           font=("Segoe UI", 8, "bold"))
        g = grp(bar2, "Nouveau")
        bt(g, "Nouveau rayon  →",
           lambda: (E.update(projet=None, A=None, B=None), etape1()), 17,
           bg="#c9e7c9", font=("Segoe UI", 8, "bold"))
        g = grp(bar2, f"Datation ({len(proj)} rayon(s))")
        bt(g, "DATER  →", etape3, 12, bg="#cfe2f7",
           font=("Segoe UI", 8, "bold"))
    dire("choisissez un jeu d'images, ou préparez-en un nouveau")

# ===================================================================
#  ÉTAPE 1 — rayon et échelle
# ===================================================================
def etape1():
    E["phase"] = 1; E["mode"] = "rayon"; E["cal2"] = []
    montrer_canvas(); fig.clear(); vider()
    ax = fig.add_subplot(111)
    E.setdefault("fondi", -1)
    if E["fondi"] >= E["nv"]: E["fondi"] = -1
    E["im1"] = ax.imshow(E["apercu"] if E["fondi"] < 0 else apercu_vue(E["fondi"]))
    ax.set_xticks([]); ax.set_yticks([])
    E["ax1"] = ax; E["art"] = []

    def titre_vue():
        return ("fusion" if E["fondi"] < 0
                else f"vue {E['fondi']+1} — {noms_vues()[E['fondi']]}")

    def maj():
        for o in E["art"]:
            try: o.remove()
            except Exception: pass
        E["art"] = []
        if E["mode"] == "rayon":
            ax.set_title("1er clic : LE CENTRE de l'arbre   |   "
                         "2e clic : le bout du rayon"
                         f"           [ image affichée : {titre_vue()} ]",
                         fontweight="bold")
            if E["A"]:
                E["art"] += ax.plot(*E["A"], "o", ms=11, mfc="none",
                                    mec="#ff3b30", mew=2.5)
            if E["B"]:
                E["art"] += ax.plot(*E["B"], "o", ms=11, mfc="none",
                                    mec="#34c759", mew=2.5)
            if E["A"] and E["B"]:
                E["art"] += ax.plot([E["A"][0], E["B"][0]],
                                    [E["A"][1], E["B"][1]], "-",
                                    color="#ffd60a", lw=2)
                d = np.hypot(E["B"][0]-E["A"][0], E["B"][1]-E["A"][1]) \
                    * E["cal"]["reduction"]
                s = (f"rayon de {d/pxcm():.2f} cm" if pxcm()
                     else f"rayon de {d:.0f} px (échelle non calibrée)")
                dire(s + " — « Valider le rayon » ou « Effacer »")
            elif E["A"]: dire("centre placé — cliquez le bout du rayon")
            else: dire("cliquez le CENTRE de l'arbre")
        else:
            ax.set_title("CALIBRATION : cliquez deux points dont vous connaissez "
                         f"la distance réelle           [ {titre_vue()} ]",
                         fontweight="bold", color="#b35c00")
            for p_ in E["cal2"]:
                E["art"] += ax.plot(*p_, "o", ms=11, mfc="none",
                                    mec="#0a84ff", mew=2.5)
            if len(E["cal2"]) == 2:
                E["art"] += ax.plot([E["cal2"][0][0], E["cal2"][1][0]],
                                    [E["cal2"][0][1], E["cal2"][1][1]], "-",
                                    color="#0a84ff", lw=2)
            dire(f"calibration : {len(E['cal2'])}/2 point(s)")
        canvas.draw_idle()

    def clic(ev):
        if ev.inaxes is not ax or ev.xdata is None or E["phase"] != 1: return
        p_ = (float(ev.xdata), float(ev.ydata))
        if E["mode"] == "rayon":
            if E["A"] is None: E["A"] = p_
            elif E["B"] is None: E["B"] = p_
            else: E["A"] = p_; E["B"] = None
        else:
            E["cal2"].append(p_)
            if len(E["cal2"]) > 2: E["cal2"] = [p_]
            if len(E["cal2"]) == 2:
                maj()
                dpx = np.hypot(E["cal2"][1][0]-E["cal2"][0][0],
                               E["cal2"][1][1]-E["cal2"][0][1]) \
                      * E["cal"]["reduction"]
                v = simpledialog.askfloat(
                    "Échelle", "Distance réelle entre les deux points, en cm :",
                    minvalue=0.01)
                if v:
                    E["cal"]["px_par_cm"] = dpx/v
                    json.dump(E["cal"], open(os.path.join(dossier_jeu(),
                                                          "calib.json"), "w"),
                              indent=1)
                    dire(f"échelle enregistrée : {dpx/v:.1f} px/cm")
                E["mode"] = "rayon"; E["cal2"] = []
                fond(E.pop("fond_avant", -1))   # on revient à l'image de travail
        maj()
    E["cid1"] = canvas.mpl_connect("button_press_event", clic)

    g = grp(bar1, "Rayon")
    bt(g, "Effacer les points", lambda: (E.update(A=None, B=None), maj()), 17)
    bt(g, "Valider le rayon  →", valider, 19, bg="#c9e7c9",
       font=("Segoe UI", 8, "bold"))
    g = grp(bar1, f"Échelle : {f'{pxcm():.1f} px/cm' if pxcm() else 'non calibrée'}")
    def mode_cal():
        E["mode"] = "calibration"; E["cal2"] = []
        ie = idx_echelle()                 # la règle est sur cette vue-là
        if ie is not None and E["fondi"] != ie:
            E["fond_avant"] = E["fondi"]   # pour y revenir après la mesure
            fond(ie)
        maj()
    bt(g, "Calibrer l'échelle", mode_cal, 16, bg="#ffe0b2")

    g = grp(bar1, "Vue affichée")
    vv = tk.StringVar()
    opts = ["Fusion (image de travail)"] + [
        f"{i+1}. {n}" + ("  (règle)" if i == idx_echelle() else "")
        for i, n in enumerate(noms_vues())]
    cb = ttk.Combobox(g, textvariable=vv, width=30, state="readonly", values=opts)
    cb.pack(side=tk.LEFT, padx=3)
    bt(g, "Vues à fusionner…", lambda: choisir_vues(etape1), 17, bg="#ffe0b2")

    def fond(i):
        """change l'image de fond ET le sélecteur : les deux ne doivent
        jamais diverger, sinon on ne sait plus ce qu'on regarde"""
        i = i if -1 <= i < E["nv"] else -1
        E["fondi"] = i
        E["im1"].set_data(E["apercu"] if i < 0 else apercu_vue(i))
        vv.set(opts[i+1])
        maj()
    cb.bind("<<ComboboxSelected>>", lambda e: fond(opts.index(vv.get())-1))

    g = grp(bar1, "Retour")
    bt(g, "Jeux et travaux", etape0, 14)
    fond(E["fondi"])

def valider():
    if not (E["A"] and E["B"]):
        dire("placez d'abord les deux points"); return
    if not pxcm():
        if not messagebox.askyesno(
                "Échelle non calibrée",
                "L'échelle n'est pas connue : les largeurs seront en pixels.\n"
                "La datation reste possible (elle ignore l'échelle).\n\n"
                "Continuer quand même ?"):
            return
    canvas.mpl_disconnect(E["cid1"])
    dire("extraction du rayon..."); root.update()
    extraire(); etape2()

# ===================================================================
#  extraction du ruban
# ===================================================================
def extraire():
    RED = E["cal"]["reduction"]; PILE = E["pile"]
    A = np.array(E["A"])*RED; B = np.array(E["B"])*RED
    v = B-A; L = float(np.hypot(*v)); u = v/L; n = np.array([-u[1], u[0]])
    t = np.arange(0.0, L, 1.0)
    off = np.arange(-DEMI_PX, DEMI_PX+1, PAS_V)
    X = A[0]+t[:, None]*u[0]+off[None, :]*n[0]
    Y = A[1]+t[:, None]*u[1]+off[None, :]*n[1]
    H, W = PILE.shape[1], PILE.shape[2]
    X = np.clip(X, 0, W-1); Y = np.clip(Y, 0, H-1)
    x0, y0 = int(X.min()), int(Y.min())
    sub0 = np.asarray(PILE[:, y0:int(Y.max())+2, x0:int(X.max())+2], np.float32)/255.
    Xs, Ys = X-x0, Y-y0
    S = np.stack([np.stack([map_coordinates(sub0[k, ..., c], [Ys, Xs], order=1)
                            for c in range(3)], -1).transpose(1, 0, 2)
                  for k in range(sub0.shape[0])])
    del sub0
    ut = [k for k in fusion_idx() if k < S.shape[0]] or list(range(S.shape[0]))
    fus = fusionner(S[ut], 12.0, 40.0, 150.0)

    def reh(im, sig=55.0, k=2.4):
        bse = gaussian_filter(im, (sig, sig, 0))
        o = bse+(im-bse)*k
        lo, hi = np.percentile(o, [1, 99])
        return np.clip((o-lo)/(hi-lo), 0, 1)

    # seules les vues fusionnées composent le ruban ; celle à la règle ne
    # sert qu'au clic d'échelle (appareil et poutre immobiles)
    E["imgs"] = [reh(fus)]+[reh(S[k]) for k in ut]
    E["noms"] = ["Référence (fusion)"]+[f"Écl. {j+1}" for j in range(len(ut))]
    E["gris"] = [x.mean(axis=2) for x in E["imgs"]]
    E["unit"] = "cm" if pxcm() else "px"
    E["cm"] = t/pxcm() if pxcm() else t
    E["L0"] = int(np.argmin(np.abs(off)))
    E["mmr"] = PAS_V/(pxcm()/10.0) if pxcm() else PAS_V
    E["ny"] = E["imgs"][0].shape[0]
    E["rings"] = []; E["doubt"] = []; E["sel"] = None
    G0 = E["gris"][0]
    ppc = pxcm() or 100.0
    tex = gaussian_filter1d(np.std(G0-gaussian_filter(G0, (0, 30)), axis=0),
                            max(3, int(0.25*ppc)))
    ref = float(np.median(tex[:max(10, int(2*ppc))]))
    kk = len(tex)-1; wv = max(3, int(0.3*ppc))
    while kk > int(ppc) and (tex[max(0, kk-wv):kk] < 0.45*ref).all(): kk -= 1
    E["fin"] = float(E["cm"][kk])

def auto_detection():
    ppm = (pxcm() or 100.0)/10.0
    G = E["imgs"][0]; L0 = E["L0"]
    d2 = max(4, int(135/PAS_V))
    sl = slice(max(0, L0-d2), L0+d2+1)
    g = G[sl].mean(axis=2).mean(axis=0)
    d = g-gaussian_filter1d(g, max(3, int(6*ppm)))
    rms = np.sqrt(uniform_filter1d(d*d, max(9, int(25*ppm)))+1e-12)
    z = gaussian_filter1d(d/np.maximum(rms, rms.mean()*0.3), max(1, 0.15*ppm))
    mins, _ = find_peaks(-z, prominence=0.35, distance=max(3, int(0.55*ppm)))
    grad = np.gradient(gaussian_filter1d(z, 3.0))
    lead = []
    for m in mins:
        a0 = max(0, m-int(0.9*ppm))
        lead.append(a0+int(np.argmin(grad[a0:m+1])) if m > a0 else int(m))
    lead = np.unique(np.array(lead, int))
    lead = lead[E["cm"][lead] <= E["fin"]+0.05]
    memo()
    E["rings"] = sorted(float(E["cm"][i]) for i in lead)
    E["doubt"] = [False]*len(E["rings"]); E["sel"] = None
    E["prof"] = z
    lp.set_data(E["cm"], z); axP.relim(); axP.autoscale_view(scaley=True)
    redraw()

# ===================================================================
#  ÉTAPE 2
# ===================================================================
axI = axP = im = lp = sld = None
def etape2():
    global axI, axP, im, lp, sld
    E["phase"] = 2; E["undo"] = []
    st = E.setdefault("st", {})
    st.update(x0=0.0, win=2.0 if pxcm() else E["cm"][-1]/6, demi=6.0,
              gamma=1.0, src=0, nb=False, drag=None, pan=None, yref=0.0)
    montrer_canvas(); fig.clear(); vider()
    axI = fig.add_axes([0.05, 0.33, 0.935, 0.62])
    axP = fig.add_axes([0.05, 0.09, 0.935, 0.21], sharex=axI)
    ny, L0, mmr, cm = E["ny"], E["L0"], E["mmr"], E["cm"]
    E["ytop"] = (0-L0)*mmr; E["ybot"] = (ny-1-L0)*mmr
    im = axI.imshow(img(0), aspect="auto", cmap="gray",
                    extent=[cm[0], cm[-1], E["ybot"], E["ytop"]],
                    interpolation="bilinear", vmin=0, vmax=1)
    axI.set_ylabel("mm" if pxcm() else "px", fontsize=9)
    E["lref"] = axI.axhline(0.0, color="#00e5ff", lw=1.8)
    E["prof"] = np.zeros(len(cm))
    lp, = axP.plot(cm, E["prof"], lw=.8, color="#2a4d7a")
    axP.axhline(0, color="k", lw=.4); axP.grid(alpha=.3)
    axP.set_xlabel(f"distance depuis le centre ({E['unit']})", fontsize=9)
    for a_ in (axI, axP): a_.axvline(E["fin"], color="#0a84ff", lw=2, ls="--")
    E["vI"] = []; E["vP"] = []; E["lab"] = []
    for nm, fn in (("button_press_event", press), ("motion_notify_event", motion),
                   ("button_release_event", release), ("scroll_event", scroll)):
        E.setdefault("cids", []).append(canvas.mpl_connect(nm, fn))

    g = grp(bar1, "Cernes")
    bt(g, "AUTO-DÉTECTION", auto_detection, 15, bg="#cfe2f7",
       font=("Segoe UI", 8, "bold"))
    bt(g, "Tout effacer", vider_cernes, 11)
    bt(g, "Annuler", annuler, 8)
    bt(g, "ENREGISTRER", enregistrer, 12, bg="#c9e7c9",
       font=("Segoe UI", 8, "bold"))
    g = grp(bar1, "Cerne DOUTEUX (ou double-clic)")
    bt(g, "Marquer / démarquer", basc_doute, 18, bg="#ffe0b2")
    bt(g, "Douteux suivant", doute_suivant, 14)
    g = grp(bar1, "Déplacement")
    for t_, f in (("<<", -.9), ("<", -.25), (">", .25), (">>", .9)):
        bt(g, t_, lambda f=f: pan(f), 3)
    g = grp(bar1, "Zoom")
    bt(g, "+", lambda: zoom(.7), 3); bt(g, "-", lambda: zoom(1/.7), 3)

    g2 = tk.Frame(bar2); g2.pack(side=tk.TOP, fill=tk.X)
    gg = grp(g2, "Bande visible")
    bt(gg, "Plus haute", lambda: bande(1.4), 10)
    bt(gg, "Moins haute", lambda: bande(1/1.4), 11)
    gg = grp(g2, "Ligne de référence")
    bt(gg, "Monter", lambda: bouge(-0.4), 8)
    bt(gg, "Descendre", lambda: bouge(0.4), 9)
    bt(gg, "Recentrer", lambda: bouge(-E["st"]["yref"]), 9)
    gg = grp(g2, "Image")
    for i, n in enumerate(E["noms"]):
        bt(gg, n, lambda i=i: source(i), 12 if i == 0 else 6)
    bt(gg, "N&B", basc_nb, 4)
    gg = grp(g2, "Contraste")
    bt(gg, "+", lambda: contr(1.25), 3); bt(gg, "-", lambda: contr(1/1.25), 3)
    gg = grp(g2, "Vue")
    bt(gg, "Initiale", reinit, 8)
    bt(gg, "Redéfinir le rayon", etape1, 17)
    bt(gg, "Jeux et travaux", etape0, 14)
    bt(gg, "DATER  →", etape3, 11, bg="#cfe2f7",
       font=("Segoe UI", 8, "bold"))

    g3 = tk.Frame(bar2); g3.pack(side=tk.TOP, fill=tk.X, pady=(2, 0))
    tk.Label(g3, text="position :", font=("Segoe UI", 8)).pack(side=tk.LEFT)
    sld = tk.Scale(g3, from_=float(cm[0]), to=float(cm[-1]),
                   resolution=(cm[-1]-cm[0])/2000, orient=tk.HORIZONTAL,
                   showvalue=False)
    sld.pack(side=tk.LEFT, fill=tk.X, expand=True)
    sld.config(command=lambda v: (E["st"].update(x0=float(v)), vue(False)))
    redraw(); vue()

# ===================================================================
#  ÉTAPE 3 — datation et meilleurs matchs
# ===================================================================
E3 = {}

def indice_bp(v, n=5):
    """indice de Baillie-Pilcher : la largeur rapportee a la moyenne mobile.
    C'est la courbe lisible, celle qu'on superpose."""
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return 100.0*v/np.clip(mm, 1e-6, None)

def etape3():
    E["phase"] = 3
    vider()
    canvas.get_tk_widget().pack_forget()
    p = E.get("panneau3")
    if p is not None:
        try: p.destroy()
        except Exception: pass
    P = tk.Frame(zone); P.pack(fill=tk.BOTH, expand=True)
    E["panneau3"] = P
    P.grid_rowconfigure(1, weight=3); P.grid_rowconfigure(2, weight=4)
    P.grid_columnconfigure(0, weight=2); P.grid_columnconfigure(1, weight=3)

    # ---- ligne 0 : les rayons du jeu ----------------------------------
    haut = tk.Frame(P); haut.grid(row=0, column=0, columnspan=2,
                                  sticky="ew", padx=6, pady=(6, 2))
    fichiers = sorted(glob.glob(os.path.join(dossier_projets(), "*.json")))
    E3["rayons"] = []
    for f in fichiers:
        try: E3["rayons"].append(DD.charger_projet(f))
        except Exception: traceback.print_exc()
    if not E3["rayons"]:
        tk.Label(haut, fg="#a00", font=("Segoe UI", 10),
                 text="Aucun rayon enregistré pour ce jeu. "
                      "Mesurez et enregistrez un rayon d'abord.").pack(anchor="w")
    lf = ttk.LabelFrame(haut, text="Rayons à combiner")
    lf.pack(side=tk.LEFT, padx=(0, 10))
    E3["coches"] = []
    for i, r in enumerate(E3["rayons"]):
        v = tk.BooleanVar(value=True); E3["coches"].append(v)
        tk.Checkbutton(lf, variable=v, font=("Segoe UI", 8),
                       text=f"{r['nom'][-14:]}  ({len(r['positions_cm'])} cernes, "
                            f"{r['largeurs_mm'].mean():.2f} mm)"
                       ).pack(anchor="w")
    lf2 = ttk.LabelFrame(haut, text="Réglages")
    lf2.pack(side=tk.LEFT, padx=(0, 10))
    E3["minov"] = tk.IntVar(value=DD.MINOV)
    E3["ts"] = tk.DoubleVar(value=DD.TS)
    for txt, var, de, a, pas in (("recouvrement min. (ans)", E3["minov"], 15, 90, 1),
                                 ("seuil t", E3["ts"], 2.0, 6.0, 0.1)):
        f_ = tk.Frame(lf2); f_.pack(anchor="w")
        tk.Label(f_, text=txt, font=("Segoe UI", 8), width=20,
                 anchor="w").pack(side=tk.LEFT)
        tk.Spinbox(f_, from_=de, to=a, increment=pas, textvariable=var,
                   width=6, font=("Segoe UI", 8)).pack(side=tk.LEFT)
    E3["accord"] = tk.Label(haut, justify="left", anchor="nw",
                            font=("Consolas", 8), fg="#333")
    E3["accord"].pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

    # ---- ligne 1 : deux tableaux --------------------------------------
    ga = ttk.LabelFrame(P, text="Années candidates")
    ga.grid(row=1, column=0, sticky="nsew", padx=(6, 3), pady=2)
    cols = ("annee", "score", "nb", "couv", "glk", "t", "marge")
    tit = ("année", "score", "conc.", "couv.", "GLK %", "t max", "avance")
    E3["tab_a"] = ttk.Treeview(ga, columns=cols, show="headings", height=7)
    for c, t_ in zip(cols, tit):
        E3["tab_a"].heading(c, text=t_)
        E3["tab_a"].column(c, width=62, anchor="e")
    E3["tab_a"].column("annee", width=70)
    E3["tab_a"].pack(fill=tk.BOTH, expand=True, side=tk.LEFT)
    ttk.Scrollbar(ga, orient="vertical", command=E3["tab_a"].yview
                  ).pack(side=tk.RIGHT, fill=tk.Y)
    E3["tab_a"].bind("<<TreeviewSelect>>", lambda e: choisir_annee())

    gm = ttk.LabelFrame(P, text="Meilleurs matchs — séries du référentiel")
    gm.grid(row=1, column=1, sticky="nsew", padx=(3, 6), pady=2)
    cols2 = ("t", "glk", "recouv", "serie", "fichier", "periode")
    tit2 = ("t", "GLK %", "recouv.", "série", "fichier", "période")
    E3["tab_m"] = ttk.Treeview(gm, columns=cols2, show="headings", height=7)
    for c, t_, w_ in zip(cols2, tit2, (55, 60, 60, 190, 150, 100)):
        E3["tab_m"].heading(c, text=t_)
        E3["tab_m"].column(c, width=w_,
                           anchor="w" if c in ("serie", "fichier") else "e")
    E3["tab_m"].pack(fill=tk.BOTH, expand=True, side=tk.LEFT)
    ttk.Scrollbar(gm, orient="vertical", command=E3["tab_m"].yview
                  ).pack(side=tk.RIGHT, fill=tk.Y)
    E3["tab_m"].bind("<<TreeviewSelect>>", lambda e: tracer())

    # ---- ligne 2 : la figure ------------------------------------------
    from matplotlib.figure import Figure
    E3["fig"] = Figure(figsize=(12, 3.6), dpi=100)
    E3["cv"] = FigureCanvasTkAgg(E3["fig"], master=P)
    E3["cv"].get_tk_widget().grid(row=2, column=0, columnspan=2,
                                  sticky="nsew", padx=6, pady=(2, 6))

    # ---- barre de boutons ---------------------------------------------
    g = grp(bar1, "Datation")
    bt(g, "CALCULER", calculer3, 12, bg="#c9e7c9",
       font=("Segoe UI", 8, "bold"))
    E3["btn_h"] = bt(g, "Test de hasard", hasard3, 14, bg="#ffe0b2")
    bt(g, "Arrêter", arreter3, 9)
    g = grp(bar1, "Sortie")
    bt(g, "Exporter (CSV + PNG)", exporter3, 20, bg="#cfe2f7")
    g = grp(bar1, "Retour")
    bt(g, "Le rayon", lambda: etape2() if E.get("imgs") else etape1(), 11)
    bt(g, "Jeux et travaux", etape0, 14)
    E3["prog"] = ttk.Progressbar(bar2, mode="determinate", length=340)
    E3["prog"].pack(side=tk.LEFT, padx=8, pady=3)
    E3["msg"] = tk.Label(bar2, text="", font=("Segoe UI", 8), anchor="w")
    E3["msg"].pack(side=tk.LEFT, fill=tk.X, expand=True)

    if E3["rayons"]: calculer3()
    else: dire("aucun rayon enregistré dans ce jeu")


def rayons_choisis():
    return [r for r, v in zip(E3["rayons"], E3["coches"]) if v.get()]


def calculer3():
    """serie moyenne, accord entre rayons, puis annees candidates"""
    R = rayons_choisis()
    if not R:
        dire("cochez au moins un rayon"); return
    Ws = [r["largeurs_mm"] for r in R]
    if len(Ws) > 1:
        M, info = DD.serie_moyenne(Ws)
        lags, ecarts = DD.coherence_decalages(Ws)
        court = [r["nom"].split("_")[-1] or r["nom"][-6:] for r in R]
        lignes = ["accord entre rayons (décalage libre) :"]
        for (i, j), d in lags.items():
            lignes.append(
                f"  {court[i]} - {court[j]} : r = {d['r']:+.3f} "
                f"(hasard {d['seuil']:.2f})  décalage {d['decalage']:+d}"
                f"   {'OK' if d['significatif'] else 'NON SIGNIFICATIF'}")
        if ecarts:
            ok = all(e["ecart"] == 0 for e in ecarts)
            lignes.append("  triangles des decalages : "
                          + ("coherents" if ok else
                             "INCOHERENTS -> erreur de comptage probable "
                             + str([e["ecart"] for e in ecarts])))
    else:
        M, info = np.asarray(Ws[0], float), None
        lignes = ["un seul rayon : aucun controle croise possible"]
    E3["M"] = M
    E3["accord"].config(text="\n".join(lignes))

    mv = int(E3["minov"].get()); ts = float(E3["ts"].get())
    if mv > len(M)-2:
        mv = max(15, len(M)-2); E3["minov"].set(mv)
        lignes.append(f"  recouvrement ramene a {mv} (serie de {len(M)} largeurs)")
        E3["accord"].config(text="\n".join(lignes))
    dire(f"balayage de {len(M)} largeurs sur le referentiel..."); root.update()
    try:
        C = corpus()
    except RuntimeError as ex:
        messagebox.showerror("Référentiel absent", str(ex)); dire(""); return
    t0 = time.time()
    E3["cands"] = DD.candidats(C, M, minov=mv, ts=ts, n=8)
    dt = time.time()-t0
    E3["tab_a"].delete(*E3["tab_a"].get_children())
    sc = [c["score"] for c in E3["cands"]]
    for k, c in enumerate(E3["cands"]):
        marge = c["score"]-(sc[k+1] if k+1 < len(sc) else 0)
        E3["tab_a"].insert("", "end", iid=str(c["annee"]),
                           values=(c["annee"], f"{c['score']:.1f}",
                                   f"{c['nb']:.0f}", f"{c['ns']:.0f}",
                                   f"{c['glk']:.1f}", f"{c['t_max']:.2f}",
                                   f"{marge:+.1f}"))
    if E3["cands"]:
        E3["tab_a"].selection_set(str(E3["cands"][0]["annee"]))
        choisir_annee()
        dire(f"{len(M)} largeurs, {len(E3['cands'])} hypotheses "
             f"({dt*1000:.0f} ms) — meilleure : {E3['cands'][0]['annee']}")
    else:
        E3["tab_m"].delete(*E3["tab_m"].get_children())
        dire("aucun calage ne ressort : serie trop courte ou "
             "recouvrement trop exigeant")


def choisir_annee():
    s = E3["tab_a"].selection()
    if not s or "M" not in E3: return
    an = int(s[0]); E3["annee"] = an
    try:
        E3["matchs"] = DD.matchs(corpus(), E3["M"], an,
                                 minov=int(E3["minov"].get()),
                                 ts=float(E3["ts"].get()))
    except ValueError as ex:
        dire(str(ex)); return
    E3["tab_m"].delete(*E3["tab_m"].get_children())
    for m in E3["matchs"]:
        E3["tab_m"].insert("", "end", iid=str(m["indice"]),
                           values=(f"{m['t']:.2f}",
                                   f"{m['glk']:.1f}" if m["glk"] else "",
                                   m["recouvrement"], m["serie"], m["fichier"],
                                   f"{m['debut']}-{m['fin']}"))
    if E3["matchs"]:
        E3["tab_m"].selection_set(str(E3["matchs"][0]["indice"]))
    tracer()


def tracer():
    """notre serie et la reference choisie, sur l'axe des annees"""
    if "M" not in E3 or "annee" not in E3: return
    M = E3["M"]; an = E3["annee"]
    ans = np.arange(an-len(M)+1, an+1)
    f = E3["fig"]; f.clear()
    a1 = f.add_axes([.06, .58, .92, .34])
    a2 = f.add_axes([.06, .13, .92, .40], sharex=a1)
    a1.fill_between(ans, 0, M, color="#3b6ea5", alpha=.35, lw=0)
    a1.plot(ans, M, color="#1f4e79", lw=1.4)
    a1.set_ylabel("largeur\n(mm)", fontsize=8)
    a1.grid(alpha=.3); a1.tick_params(labelsize=8)
    a1.set_title(f"série mesurée, calée sur {ans[0]} – {an}", fontsize=9,
                 fontweight="bold", loc="left")
    a2.plot(ans, indice_bp(M), color="#1f4e79", lw=1.8, label="la poutre")
    s = E3["tab_m"].selection()
    if s:
        j = int(s[0]); C = corpus(); ref = C.series[j]
        d0 = int(ref["ORI"]); v = np.asarray(ref["vals"], float)
        ib = indice_bp(v); ar = np.arange(d0, d0+len(v))
        m = (ar >= ans[0]) & (ar <= ans[-1])
        a2.plot(ar[m], ib[m], color="#c1443c", lw=1.6,
                label=f"{ref['name']}  (t = {dict((x['indice'], x['t']) for x in E3['matchs']).get(j, float('nan')):.2f})")
    a2.axhline(100, color="k", lw=.5, alpha=.5)
    a2.set_ylabel("indice\n(base 100)", fontsize=8)
    a2.set_xlabel("année", fontsize=8)
    a2.grid(alpha=.3); a2.tick_params(labelsize=8)
    a2.legend(fontsize=8, loc="upper left")
    E3["cv"].draw_idle()


def hasard3():
    """test de hasard, en tache de fond : le GUI doit rester vivant"""
    if "M" not in E3: dire("calculez d'abord"); return
    if E3.get("fil") and E3["fil"].is_alive():
        dire("un test est deja en cours"); return
    M = E3["M"]; mv = int(E3["minov"].get()); ts = float(E3["ts"].get())
    cible = E3.get("annee")
    N = 200
    q = queue.Queue(); E3["q"] = q; E3["stop"] = False
    E3["prog"].config(maximum=N, value=0)
    E3["btn_h"].config(state="disabled")
    C = corpus()

    def travail():
        try:
            sc = []; an = []
            for i, ws in enumerate(DD.substituts(M, N, graine=0)):
                if E3["stop"]: break
                d = DD.dater(C, ws, minov=mv, ts=ts)
                if d: sc.append(d["score"]); an.append(d["annee"])
                q.put(("avance", i+1))
            q.put(("fini", (np.array(sc), np.array(an))))
        except Exception as ex:
            traceback.print_exc(); q.put(("erreur", str(ex)))

    def surveiller():
        try:
            while True:
                k, v = q.get_nowait()
                if k == "avance":
                    E3["prog"]["value"] = v
                    E3["msg"].config(text=f"test de hasard : {v}/{N}")
                elif k == "erreur":
                    E3["btn_h"].config(state="normal")
                    E3["msg"].config(text="erreur : "+v); return
                else:
                    fin_hasard(*v); E3["btn_h"].config(state="normal"); return
        except queue.Empty:
            pass
        if E3.get("fil") and E3["fil"].is_alive():
            root.after(120, surveiller)
        else:
            E3["btn_h"].config(state="normal")

    def fin_hasard(sc, an):
        d0 = DD.dater(C, M, minov=mv, ts=ts)
        if d0 is None or not len(sc):
            E3["msg"].config(text="test interrompu"); return
        p_sc = float((sc >= d0["score"]).mean())
        txt = (f"{len(sc)} substituts — un score aussi bon obtenu par hasard "
               f"dans {100*p_sc:.1f} % des cas")
        if cible is not None:
            p_an = float((np.abs(an-cible) <= 2).mean())
            uni = 100*5.0/max(corpus().NY-len(M), 1)
            txt += (f"  |  tombant a ±2 ans de {cible} : {100*p_an:.1f} % "
                    f"(hasard uniforme {uni:.1f} %)")
            E3["hasard"] = {"p_score": p_sc, "p_annee": p_an, "n": len(sc)}
        else:
            E3["hasard"] = {"p_score": p_sc, "n": len(sc)}
        E3["msg"].config(text=txt)
        E3["scores_h"] = sc; E3["annees_h"] = an

    E3["fil"] = threading.Thread(target=travail, daemon=True)
    E3["fil"].start(); root.after(120, surveiller)


def arreter3():
    E3["stop"] = True
    E3["msg"].config(text="arret demande...")


def exporter3():
    if "matchs" not in E3 or "annee" not in E3:
        dire("rien a exporter"); return
    jeu = E["jeu"][0] if E["jeu"] else "jeu"
    an = E3["annee"]; M = E3["M"]
    base = f"datation_{jeu}_{an}"
    pc = os.path.join(OUT, base+".csv")
    with open(pc, "w", encoding="utf-8") as f:
        R = rayons_choisis()
        f.write(f"# datation {jeu} — dernier cerne {an}, "
                f"serie {an-len(M)} - {an}\n")
        f.write(f"# rayons : {', '.join(r['nom'] for r in R)}\n")
        f.write(f"# recouvrement min {E3['minov'].get()}, "
                f"seuil t {E3['ts'].get()}\n")
        if E3.get("hasard"):
            h = E3["hasard"]
            f.write(f"# test de hasard : score atteint dans "
                    f"{100*h['p_score']:.1f} % des {h['n']} substituts\n")
        f.write("t,glk,recouvrement,serie,fichier,debut,fin\n")
        for m in E3["matchs"]:
            gl = "" if m["glk"] is None else format(m["glk"], ".2f")
            f.write(f"{m['t']:.3f},{gl},{m['recouvrement']},"
                    f"\"{m['serie']}\",{m['fichier']},{m['debut']},{m['fin']}\n")
    pp = os.path.join(OUT, base+".png")
    E3["fig"].savefig(pp, dpi=150, facecolor="white")
    dire(f"exporte : livrables/{base}.csv et .png "
         f"({len(E3['matchs'])} matchs)")


def img(i):
    st = E["st"]
    x = E["gris"][i] if st["nb"] else E["imgs"][i]
    return np.clip((np.clip(x, 0, 1)-0.5)*st["gamma"]+0.5, 0, 1)

def memo():
    E["undo"].append((list(E["rings"]), list(E["doubt"])))
    if len(E["undo"]) > 300: E["undo"].pop(0)
def tri():
    if not E["rings"]: return
    z = sorted(zip(E["rings"], E["doubt"]))
    E["rings"] = [a for a, _ in z]; E["doubt"] = [b for _, b in z]

def coul(i):
    r = E["rings"]
    if E["doubt"][i]: return "#ff9500", 2.2, (0, (4, 3))
    if i == 0: return "#ff3b30", 1.1, "-"
    w = (r[i]-r[i-1])*(10 if pxcm() else 1)
    lo, hi = (0.4, 3.2) if pxcm() else (0.4*(pxcm() or 50)/10, 1e9)
    if w < lo or w > hi: return "#ff2bd6", 2.0, "-"
    if (i+1) % 10 == 0: return "#ffd60a", 2.0, "-"
    return "#ff3b30", 1.1, "-"

def redraw():
    for o in E["vI"]+E["vP"]+E["lab"]:
        try: o.remove()
        except Exception: pass
    E["vI"] = []; E["vP"] = []; E["lab"] = []
    st = E["st"]
    for i, r in enumerate(E["rings"]):
        c, lw, ls = coul(i)
        if E["sel"] == i: lw += 1.6
        E["vI"].append(axI.axvline(r, color=c, lw=lw, ls=ls, alpha=.95))
        E["vP"].append(axP.axvline(r, color=c, lw=lw, ls=ls, alpha=.55))
        if (i+1) % 10 == 0:
            E["lab"].append(axI.text(r, st["yref"]-st["demi"]*0.82, str(i+1),
                                     color="#ffd60a", fontsize=9, ha="center",
                                     fontweight="bold"))
    etat(); canvas.draw_idle()

def etat(msg=None):
    st = E["st"]; r = E["rings"]
    if msg is None:
        if len(r) > 1:
            k = 10 if pxcm() else 1
            d = np.diff(r)*k
            un = "mm" if pxcm() else "px"
            nd = int(sum(E["doubt"]))
            msg = (f"[{E['jeu'][0]}] {len(r)} cernes  |  moy {d.mean():.2f} {un} "
                   f"(min {d.min():.2f} / max {d.max():.2f})  |  {nd} douteux"
                   f"  |  bois 0-{E['fin']:.2f} {E['unit']}  |  {E['noms'][st['src']]}"
                   f"{' N&B' if st['nb'] else ''}")
        else:
            msg = (f"[{E['jeu'][0]}] {len(r)} cerne(s) — cliquez AUTO-DÉTECTION  |  "
                   f"rayon 0-{E['cm'][-1]:.2f} {E['unit']}")
    dire(msg)

def vue(maj=True):
    st = E["st"]; cm = E["cm"]
    st["x0"] = float(np.clip(st["x0"], cm[0], cm[-1]-st["win"]))
    axI.set_xlim(st["x0"], st["x0"]+st["win"])
    st["demi"] = float(np.clip(st["demi"], 0.3, max(abs(E["ytop"]), abs(E["ybot"]))))
    axI.set_ylim(st["yref"]+st["demi"], st["yref"]-st["demi"])
    E["lref"].set_ydata([st["yref"]]*2)
    if maj and sld is not None: sld.set(st["x0"])
    etat(); canvas.draw_idle()

def near(x):
    r = E["rings"]
    if not r: return None
    a = np.abs(np.array(r)-x); i = int(a.argmin())
    return i if a[i] <= E["st"]["win"]*0.012 else None

def press(ev):
    if E["phase"] != 2 or ev.inaxes not in (axI, axP) or ev.xdata is None: return
    st = E["st"]
    if ev.button == 2: st["pan"] = (ev.x, st["x0"]); return
    i = near(ev.xdata)
    if ev.button == 3:
        if i is not None:
            memo(); E["rings"].pop(i); E["doubt"].pop(i); E["sel"] = None; redraw()
        return
    if ev.button == 1:
        if ev.dblclick and i is not None:
            memo(); E["doubt"][i] = not E["doubt"][i]; E["sel"] = i; redraw(); return
        memo()
        if i is None:
            x = float(ev.xdata); E["rings"].append(x); E["doubt"].append(False)
            tri(); i = E["rings"].index(x)
        E["sel"] = i; redraw(); st["drag"] = i

def motion(ev):
    if E["phase"] != 2: return
    st = E["st"]
    if st["pan"] is not None and ev.x is not None:
        x0px, bse = st["pan"]
        st["x0"] = bse-(ev.x-x0px)*st["win"]/axI.get_window_extent().width
        vue(); return
    if st["drag"] is None or ev.xdata is None: return
    i = st["drag"]
    E["rings"][i] = float(np.clip(ev.xdata, E["cm"][0], E["cm"][-1]))
    E["vI"][i].set_xdata([E["rings"][i]]*2); E["vP"][i].set_xdata([E["rings"][i]]*2)
    canvas.draw_idle()

def release(ev):
    if E["phase"] != 2: return
    st = E["st"]; st["pan"] = None
    if st["drag"] is not None:
        st["drag"] = None; tri(); redraw()

def scroll(ev):
    if E["phase"] != 2 or ev.xdata is None: return
    st = E["st"]
    f = .8 if ev.button == "up" else 1.25
    st["win"] = float(np.clip(st["win"]*f, (E["cm"][-1]-E["cm"][0])/400,
                              E["cm"][-1]-E["cm"][0]))
    st["x0"] = ev.xdata-st["win"]/2; vue()

def pan(f): E["st"]["x0"] += E["st"]["win"]*f; vue()
def zoom(f):
    st = E["st"]
    st["win"] = float(np.clip(st["win"]*f, (E["cm"][-1]-E["cm"][0])/400,
                              E["cm"][-1]-E["cm"][0])); vue()
def bande(f): E["st"]["demi"] *= f; vue(); redraw()
def bouge(d): E["st"]["yref"] += d; vue(); redraw()
def contr(f):
    st = E["st"]; st["gamma"] = float(np.clip(st["gamma"]*f, .4, 6.))
    im.set_data(img(st["src"])); canvas.draw_idle()
def source(i):
    if i >= len(E["imgs"]): return
    E["st"]["src"] = i; im.set_data(img(i)); etat(); canvas.draw_idle()
def basc_nb():
    st = E["st"]; st["nb"] = not st["nb"]; im.set_data(img(st["src"]))
    etat(); canvas.draw_idle()
def reinit():
    E["st"].update(x0=0., win=2. if pxcm() else E["cm"][-1]/6, demi=6.,
                   gamma=1., yref=0.)
    im.set_data(img(E["st"]["src"])); vue(); redraw()
def annuler():
    if E["undo"]:
        E["rings"], E["doubt"] = E["undo"].pop(); E["sel"] = None; redraw()
def vider_cernes():
    memo(); E["rings"] = []; E["doubt"] = []; E["sel"] = None; redraw()
def basc_doute():
    i = E["sel"]
    if i is None or i >= len(E["rings"]):
        dire("cliquez d'abord un cerne pour le sélectionner"); return
    memo(); E["doubt"][i] = not E["doubt"][i]; redraw()
def doute_suivant():
    idx = [i for i, d in enumerate(E["doubt"]) if d]
    if not idx: dire("aucun cerne douteux"); return
    st = E["st"]
    ap = [i for i in idx if E["rings"][i] > st["x0"]+st["win"]*0.6]
    i = ap[0] if ap else idx[0]
    E["sel"] = i; st["x0"] = E["rings"][i]-st["win"]/2; vue(); redraw()

def enregistrer():
    r = E["rings"]; d = E["doubt"]
    if len(r) < 2: dire("rien à enregistrer"); return
    nom = E.get("projet") or f"{E['jeu'][0]}_{time.strftime('%Y%m%d_%H%M')}"
    E["projet"] = nom
    chemin = os.path.join(dossier_projets(), nom+".json")
    if os.path.exists(chemin):
        b = os.path.join(dossier_projets(), "historique"); os.makedirs(b, exist_ok=True)
        shutil.copy2(chemin, os.path.join(
            b, f"{nom}_{time.strftime('%Y%m%d_%H%M%S')}.json"))
    json.dump({"nom": nom, "jeu": E["jeu"][0],
               "date": time.strftime("%Y-%m-%d %H:%M"),
               "px_par_cm": pxcm(), "reduction": E["cal"]["reduction"],
               "A_apercu": E["A"], "B_apercu": E["B"],
               "fin_bois_cm": E["fin"], "positions_cm": r,
               "douteux": [bool(x) for x in d],
               "largeurs_mm": (np.diff(r)*(10 if pxcm() else 1)).tolist()},
              open(chemin, "w"), indent=1)
    p = os.path.join(OUT, f"cernes_{nom}.csv")
    k = 10 if pxcm() else 1
    with open(p, "w", encoding="utf-8") as f:
        f.write(f"n,position_{E['unit']},largeur_{'mm' if pxcm() else 'px'},douteux\n")
        for i, x in enumerate(r):
            w = "" if i == 0 else f"{(x-r[i-1])*k:.3f}"
            f.write(f"{i+1},{x:.4f},{w},{1 if d[i] else 0}\n")
    etat(f"ENREGISTRÉ dans « {nom} » : {len(r)} cernes ({sum(d)} douteux) "
         f"→ livrables/cernes_{nom}.csv")

# --------------------------------------------------------------- démarrage
reg = lire_registre()
if reg:
    n0 = list(reg)[-1]
    try:                                   # on rouvre sur le dernier jeu utilisé
        d_ = open(os.path.join(BASE, "dernier.txt"),
                  encoding="utf-8-sig").read().strip()
        if d_ in reg: n0 = d_
    except Exception:
        if "poutre3" in reg: n0 = "poutre3"
    try:
        charger_jeu(n0, reg[n0])
        dire(f"jeu actif : « {n0} »")
    except Exception: traceback.print_exc()
etape0()
print(__doc__)
if __name__ == "__main__":
    root.mainloop()
