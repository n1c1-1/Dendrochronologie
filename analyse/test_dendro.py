# -*- coding: utf-8 -*-
"""Tests du noyau de datation.

    python analyse/test_dendro.py

Les tests marques [SYNTH] tournent sans 46DENDRO, sur le corpus synthetique
versionne. Les tests marques [LOT] verifient que le module rend exactement
les memes nombres que les scripts d'analyse d'origine ; ils sont ignores si
le referentiel n'est pas disponible.
"""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dendro as D

RACINE = D.RACINE
OK = []; KO = []

def verifie(nom, condition, detail=""):
    (OK if condition else KO).append(nom)
    print(f"   {'OK  ' if condition else 'ECHEC'} {nom}"
          + (f"   {detail}" if detail else ""))

def proche(a, b, tol=0.05): return abs(a-b) <= tol


# ===================================================================
print("\n[SYNTH] formule d'annee, sur un corpus dont les dates sont ecrites")
# ===================================================================
Cs = D.charger_corpus(os.path.join(RACINE, "analyse", "corpus_test"),
                      cache=False, silencieux=True)
justes = 0; total = 0
for j, s in enumerate(Cs.series):
    if "TER" not in s: continue
    o = int(s["ORI"])-Cs.Y0
    L = len(s["vals"])
    total += 1
    justes += (D.annee_fin(o, L, Cs.Y0) == int(s["TER"]))
verifie("annee_fin rend TER pour chaque serie",
        justes == total and total > 0, f"{justes}/{total}")

# les deux autres formules imaginables doivent, elles, echouer
faux = sum((Cs.Y0+int(s["ORI"])-Cs.Y0+len(s["vals"])) == int(s["TER"])
           for s in Cs.series if "TER" in s)
verifie("la variante +L est bien fausse", faux == 0, f"{faux} coincidences")


# ===================================================================
print("\n[SYNTH] on retrouve l'annee d'une serie retiree du corpus")
# ===================================================================
retrouves = 0; essais = 0
for j, s in enumerate(Cs.series):
    v = np.asarray(s["vals"], float)
    if len(v) < 90: continue
    w = v[20:20+70]
    vrai = int(s["ORI"])+20+69
    excl = np.zeros(len(Cs), bool); excl[j] = True
    d = D.dater(Cs, w, minov=45, exclure=excl, min_couvrantes=3)
    essais += 1
    if d and abs(d["annee"]-vrai) <= 1: retrouves += 1
    if essais >= 12: break
verifie("datation croisee sur le corpus synthetique",
        retrouves >= 0.7*essais, f"{retrouves}/{essais} justes a +/-1 an")


# ===================================================================
print("\n[SYNTH] serie moyenne et coherence des decalages")
# ===================================================================
v = np.asarray(Cs.series[0]["vals"], float)
rng = np.random.default_rng(7)
# trois "rayons" du meme arbre : meme signal, bruit de lecture different,
# et des departs decales de 0, 3 et 5 cernes
r1 = v[0:60]*np.exp(rng.normal(0, .10, 60))
r2 = v[3:60]*np.exp(rng.normal(0, .10, 57))
r3 = v[5:58]*np.exp(rng.normal(0, .10, 53))
lags, ecarts = D.coherence_decalages([r1, r2, r3])
# convention : indice dans a = indice dans b + decalage. r2 commence 3 cernes
# plus loin que r1, donc r2[0] est r1[3] : le decalage vaut +3.
attendus = {(0, 1): 3, (0, 2): 5, (1, 2): 2}
bons = sum(lags[k]["decalage"] == attendus[k] for k in attendus)
verifie("les decalages entre rayons sont retrouves", bons == 3,
        str({k: lags[k]["decalage"] for k in lags}))
verifie("les triangles de decalages se referment",
        all(e["ecart"] == 0 for e in ecarts),
        str([e["ecart"] for e in ecarts]))
M, info = D.serie_moyenne([r1, r2, r3])
verifie("la serie moyenne a la longueur du rayon le plus long",
        len(M) == 60, f"{len(M)} largeurs")


# ===================================================================
print("\n[SYNTH] la moyenne date mieux qu'un rayon isole")
# ===================================================================
excl = np.zeros(len(Cs), bool); excl[0] = True
d1 = D.dater(Cs, r1, minov=45, exclure=excl, min_couvrantes=3)
dm = D.dater(Cs, M, minov=45, exclure=excl, min_couvrantes=3)
verifie("le score de la moyenne depasse celui d'un rayon",
        bool(dm and d1 and dm["score"] >= d1["score"]),
        f"rayon {d1['score']:.1f} -> moyenne {dm['score']:.1f}"
        if (d1 and dm) else f"rayon={d1}, moyenne={dm}")


# ===================================================================
print("\n[LOT] memes nombres que les scripts d'origine")
# ===================================================================
try:
    C = D.charger_corpus(silencieux=True)
except RuntimeError as e:
    print("   referentiel absent, tests [LOT] ignores")
    C = None

if C is not None:
    verifie("corpus : 271 series de chene 1013-1893",
            len(C) == 271 and C.Y0 == 1013 and C.Y1 == 1893,
            f"{len(C)} series {C.Y0}-{C.Y1}")

    # -- formule d'annee sur le vrai corpus
    j2 = sum(1 for s in C.series
             if "TER" in s and s["TER"].isdigit()
             and D.annee_fin(int(s["ORI"])-C.Y0, len(s["vals"]), C.Y0)
             == int(s["TER"]))
    n2 = sum(1 for s in C.series if "TER" in s and s["TER"].isdigit())
    verifie("annee_fin rend TER sur le referentiel du Lot", j2 == n2 and n2 > 0,
            f"{j2}/{n2}")

    # -- version par FFT contre version de reference.
    # ATTENTION au reglage : avec minov=45, une serie de 34 largeurs ne peut
    # atteindre le recouvrement, la boucle sort aussitot et ne mesure rien.
    # Les cas ci-dessous exercent reellement le calcul.
    print("\n   vectorisation par FFT :")
    rng = np.random.default_rng(3)
    ecart = {}; lent = []; vite = []
    exc = np.zeros(len(C), bool); exc[::17] = True
    cas = [(34, {"minov": 25}), (34, {"minov": 25, "exclure": exc}),
           (55, {"minov": 30}), (74, {"minov": 45}),
           (74, {"minov": 45, "exclure": exc}), (110, {"minov": 60})]
    for L, kw in cas:
        w = np.clip(rng.lognormal(0.9, .45, L), .3, 15)
        t0 = time.perf_counter(); a = D.balayage(C, w, rapide=False, **kw)
        t1 = time.perf_counter(); b = D.balayage(C, w, rapide=True, **kw)
        t2 = time.perf_counter()
        lent.append(t1-t0); vite.append(t2-t1)
        for k in ("nb", "ns", "glk", "t_max", "score"):
            ecart[k] = max(ecart.get(k, 0.0), float(np.max(np.abs(a[k]-b[k]))))
    verifie("comptages identiques au calcul de reference",
            max(ecart["nb"], ecart["ns"]) == 0,
            f"nb {ecart['nb']:.0e}, ns {ecart['ns']:.0e}")
    verifie("   GLK, t et score identiques a 1e-9 pres",
            max(ecart["glk"], ecart["t_max"], ecart["score"]) < 1e-9,
            f"GLK {ecart['glk']:.1e}, t {ecart['t_max']:.1e}, "
            f"score {ecart['score']:.1e}")
    # seuil fixe sur ce qui est reellement tenu (x2,5 mesure), pas sur ce que
    # j'esperais : la premiere version vectorisee etait plus lente que la
    # boucle, et la promesse initiale d'un facteur 30 etait infondee.
    g = np.mean(lent)/max(np.mean(vite), 1e-9)
    verifie("   et plus rapide", g > 2.0,
            f"{1000*np.mean(lent):.0f} ms -> {1000*np.mean(vite):.0f} ms, "
            f"gain x{g:.1f}   (200 substituts : "
            f"{200*np.mean(lent):.0f} s -> {200*np.mean(vite):.0f} s)")

    PJ = os.path.join(RACINE, "travail4", "jeux", "sample04", "projets")
    rayons = [D.charger_projet(p) for p in sorted(
        __import__("glob").glob(os.path.join(PJ, "*.json")))]
    if len(rayons) == 3:
        w1 = rayons[0]["largeurs_mm"]
        t0 = time.time(); d = D.dater(C, w1, minov=28); dt = time.time()-t0
        verifie("poutre 4, rayon 1302 : 1439", d and d["annee"] == 1439,
                f"annee {d['annee']}, score {d['score']:.1f}, "
                f"{d['nb']:.0f} concordances, GLK {d['glk']:.1f} %, "
                f"t {d['t_max']:.2f}   [{dt:.2f} s]")
        verifie("   memes valeurs qu'avec A4_stabilite",
                d and proche(d["score"], 5.7, .05) and d["nb"] == 6
                and proche(d["glk"], 66.4, .05) and proche(d["t_max"], 4.58, .01))

        Ws = [r["largeurs_mm"] for r in rayons]
        lags, ecarts = D.coherence_decalages(Ws)
        verifie("accords entre les trois rayons de la poutre 4",
                proche(lags[(0, 1)]["r"], 0.505, .002)
                and proche(lags[(0, 2)]["r"], 0.655, .002)
                and proche(lags[(1, 2)]["r"], 0.519, .002),
                ", ".join(f"{k}: r={v['r']:.3f} lag={v['decalage']}"
                          for k, v in lags.items()))
        verifie("   le triangle des decalages se referme",
                all(e["ecart"] == 0 for e in ecarts))

        M4, info = D.serie_moyenne(Ws)
        dm = D.dater(C, M4, minov=28)
        verifie("poutre 4, serie moyenne : 1439", dm and dm["annee"] == 1439,
                f"score {dm['score']:.1f}, {dm['nb']:.0f} concordances, "
                f"GLK {dm['glk']:.1f} %, t {dm['t_max']:.2f}, "
                f"marge {dm['marge']:.1f}")
        verifie("   memes valeurs qu'avec A6_poutre4_rayons",
                dm and proche(dm["score"], 12.6, .05) and dm["nb"] == 9
                and proche(dm["glk"], 70.8, .05)
                and proche(dm["t_max"], 7.07, .01))

        # -- la liste nominative des matchs
        ms = D.matchs(C, M4, 1439, minov=28)
        verifie("matchs : autant que de concordances comptees",
                len(ms) == int(dm["nb"]), f"{len(ms)} series listees")
        verifie("   classees par t decroissant",
                all(ms[i]["t"] >= ms[i+1]["t"] for i in range(len(ms)-1)))
        verifie("   le meilleur match porte le t max du calage",
                ms and proche(ms[0]["t"], dm["t_max"], .01),
                f"{ms[0]['serie']} t={ms[0]['t']:.2f}" if ms else "")
        print("\n   les 5 meilleurs matchs a 1439 :")
        for m in ms[:5]:
            print(f"      t={m['t']:5.2f}  GLK {m['glk']:5.1f} %  "
                  f"recouv. {m['recouvrement']:2d}  {m['serie']:<28} "
                  f"[{m['fichier']}]  {m['debut']}-{m['fin']}")

    # -- poutre 3
    p3 = os.path.join(RACINE, "travail4", "projets",
                      "projet_20260822_2219.json")
    if os.path.exists(p3):
        w3 = D.charger_projet(p3)["largeurs_mm"]
        d3 = D.dater(C, w3, minov=45)
        verifie("poutre 3 (74 cernes, MINOV 45) : 1439",
                d3 and d3["annee"] == 1439,
                f"annee {d3['annee']}, {d3['nb']:.0f} concordances, "
                f"GLK {d3['glk']:.1f} %, t {d3['t_max']:.2f}")

# ===================================================================
print(f"\n{'='*62}")
print(f"{len(OK)} tests passes, {len(KO)} echecs")
if KO:
    for k in KO: print(f"   ECHEC : {k}")
    sys.exit(1)
print("tout est vert")
