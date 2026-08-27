# -*- coding: utf-8 -*-
"""Genere referentiel/SOURCES.md a partir des metadonnees TRiDaS.

Les fichiers du referentiel portent la mention « Merci de citer les auteurs.
Donnees publiques ». Ce fichier est la reponse a cette demande : il liste,
pour chaque chronologie, le site, le laboratoire, les auteurs et la notice
d'inventaire. Il se regenere avec :

    python analyse/B0_sources.py
"""
import glob, os, re, xml.etree.ElementTree as ET

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(RACINE, "referentiel", "46DENDRO")
NS = {"t": "http://www.tridas.org/1.2.2"}

def txt(e, chemin):
    n = e.find(chemin, NS)
    return (n.text or "").strip() if n is not None else ""

def joli(s):
    """les titres melangent majuscules et minuscules : CAHoRS -> Cahors"""
    s = re.sub(r"\s*-\s*Midi-[Pp]yrenees\s*$", "", s.strip())
    s = re.sub(r"(?<=[a-zA-Z])\(", " (", s)
    return s

projets = []
for p in sorted(glob.glob(os.path.join(D, "*.xml"))):
    try:
        r = ET.parse(p).getroot()
    except Exception:
        continue
    pr = r.find("t:project", NS)
    if pr is None: continue
    d = {"fichier": os.path.basename(p).replace(".xml", ".txt"),
         "titre": joli(txt(pr, "t:title")),
         "auteurs": txt(pr, "t:investigator"),
         "periode": txt(pr, "t:period"),
         "labo": ""}
    ln = pr.find("t:laboratory/t:name", NS)
    if ln is not None: d["labo"] = (ln.text or "").strip()
    m = re.search(r"notice=(\w+)", txt(pr, "t:description")
                  + " " + txt(pr, "t:comments"))
    d["notice"] = m.group(1) if m else ""
    projets.append(d)

labos = sorted({p["labo"] for p in projets if p["labo"]})
auteurs = {}
for p in projets:
    for a in re.split(r"\s*-\s*(?=[A-ZÉÈ])", p["auteurs"]):
        a = a.strip()
        if a: auteurs[a] = auteurs.get(a, 0)+1

L = []
L.append("# Sources des référentiels\n")
L.append("Ce fichier est généré par `analyse/B0_sources.py` à partir des\n"
         "métadonnées TRiDaS livrées avec les données.\n")

L.append("\n## 46DENDRO — chronologies de chêne du Lot\n")
L.append("**Données publiques, citation demandée.** Chaque fichier TRiDaS du\n"
         "corpus porte la mention :\n")
L.append("> « Merci de citer les auteurs. Données publiques, justification de\n"
         "> la construction et de la datation des chronologies sur\n"
         "> patrimoines.midipyrenees.fr »\n")
L.append(f"\n- **Auteurs** : "
         + ", ".join(f"{a} ({n} chronologies)"
                     for a, n in sorted(auteurs.items(), key=lambda x: -x[1]))
         + "\n")
L.append(f"- **Laboratoire** : {', '.join(labos)}\n")
L.append("- **Producteur** : Inventaire général du patrimoine culturel, "
         "Région Midi-Pyrénées\n")
L.append("- **Notices et rapports d'analyse** : "
         "<http://patrimoines.midipyrenees.fr/>\n")
L.append("- **Format** : TRiDaS 1.2.2 (`.xml`, métadonnées et coordonnées) "
         "et fichiers de mesures (`.txt`)\n")
L.append(f"\n{len(projets)} projets, "
         "271 séries de chêne exploitables (1013 – 1893).\n")

L.append("\n| site | année | fichier | notice |\n|---|---|---|---|\n")
for p in sorted(projets, key=lambda x: x["titre"]):
    n = (f"[{p['notice']}](http://patrimoines.midipyrenees.fr/fr/rechercher"
         f"/recherche-base-de-donnees/index.html?notice={p['notice']})"
         if p["notice"] else "—")
    L.append(f"| {p['titre']} | {p['periode'] or '—'} | `{p['fichier']}` "
             f"| {n} |\n")

L.append("\n## referentiel_lot — export dérivé\n")
L.append("`lot46_QU.rwl` et `master_lot_QU.csv` sont produits à partir de\n"
         "46DENDRO par `analyse/06_export_rwl.py` (format Tucson). Mêmes\n"
         "auteurs, même demande de citation.\n")

L.append("\n## referentiel_itrdb — chronologies de comparaison\n")
L.append("Séries de chêne européen issues de l'*International Tree-Ring Data\n"
         "Bank* (NOAA / NCEI, domaine public), utilisées seulement pour\n"
         "vérifier que le référentiel du Lot restait le plus pertinent.\n"
         "Voir <https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring>.\n")

L.append("\n## Comment citer ce travail\n")
L.append("Si vous réutilisez les datations ou les mesures de cernes de ce\n"
         "dépôt, citez à la fois ce travail et les auteurs du référentiel :\n")
L.append("> Datation dendrochronologique de quatre poutres (Dordogne, 24480),\n"
         "> 2026. Référentiel : chronologies de chêne du Lot, "
         + ", ".join(sorted(auteurs, key=lambda a: -auteurs[a]))
         + ",\n> CEDRE Besançon / Inventaire général du patrimoine, "
           "Région Midi-Pyrénées.\n")

p = os.path.join(RACINE, "referentiel", "SOURCES.md")
open(p, "w", encoding="utf-8", newline="\n").write("".join(L))
print(f"{len(projets)} projets -> {os.path.relpath(p, RACINE)}")
print("auteurs :", ", ".join(f"{a} x{n}" for a, n in
                             sorted(auteurs.items(), key=lambda x: -x[1])))
