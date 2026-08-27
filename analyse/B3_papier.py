# -*- coding: utf-8 -*-
"""Papier au format publication : deux colonnes, A4.

    python analyse/B2_figures_papier.py   # d'abord, pour les figures
    python analyse/B3_papier.py
-> livrables/papier_dendrochronologie_perigord.pdf

Le PDF porte l'adresse de l'auteur : lui et papier_auteur.json sont
exclus du depot.
"""
import os, sys
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER
from reportlab.platypus import (BaseDocTemplate, Frame, PageTemplate,
                                Paragraph, Spacer, Image, Table, TableStyle,
                                NextPageTemplate, FrameBreak, KeepTogether)

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(RACINE, "livrables")
PDF = os.path.join(OUT, "papier_dendrochronologie_perigord.pdf")

# L'identite de l'auteur vit dans un fichier a part, exclu du depot : le
# script est public, l'adresse ne l'est pas. Copiez papier_auteur.exemple.json
# en papier_auteur.json et renseignez-le.
_ID = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "papier_auteur.json")
if os.path.exists(_ID):
    import json as _json
    _c = _json.load(open(_ID, encoding="utf-8"))
    AUTEUR, COURRIEL = _c["auteur"], _c["courriel"]
else:
    AUTEUR, COURRIEL = "Prénom Nom", "prenom.nom@exemple.fr"
    print(f"! {os.path.basename(_ID)} absent : auteur générique")
TITRE = ("Datation dendrochronologique de deux poutres de chêne "
         "d'une bâtisse du Périgord")
SOUSTITRE = ("Apport du moyennage de plusieurs rayons et mesure "
             "du risque de fausse datation")

NOIR = colors.HexColor("#111111")
GRIS = colors.HexColor("#555555")
FILET = colors.HexColor("#999999")

MARGE, GOUT = 17*mm, 7*mm
LARG, HAUT = A4
COL = (LARG-2*MARGE-GOUT)/2

# ------------------------------------------------------------------ styles
def st(nom, **kw):
    base = dict(name=nom, fontName="Times-Roman", fontSize=8.6, leading=11.0,
                alignment=TA_JUSTIFY, textColor=NOIR, spaceAfter=0)
    base.update(kw)
    return ParagraphStyle(**base)

S = {
    "titre": st("titre", fontName="Times-Bold", fontSize=17, leading=20,
                alignment=TA_CENTER, spaceAfter=3),
    "soustitre": st("soustitre", fontName="Times-Italic", fontSize=10.5,
                    leading=13, alignment=TA_CENTER, textColor=GRIS,
                    spaceAfter=9),
    "auteur": st("auteur", fontSize=10.5, leading=13, alignment=TA_CENTER,
                 spaceAfter=1),
    "courriel": st("courriel", fontName="Times-Italic", fontSize=9,
                   leading=11, alignment=TA_CENTER, textColor=GRIS,
                   spaceAfter=10),
    "resume_t": st("resume_t", fontName="Times-Bold", fontSize=9,
                   leading=11, spaceAfter=2),
    "resume": st("resume", fontSize=8.4, leading=10.4, spaceAfter=6),
    "h1": st("h1", fontName="Times-Bold", fontSize=10.5, leading=12.5,
             spaceBefore=9, spaceAfter=3),
    "h2": st("h2", fontName="Times-Italic", fontSize=9.4, leading=11.5,
             spaceBefore=6, spaceAfter=2),
    "p": st("p", firstLineIndent=9),
    "p0": st("p0"),
    "leg": st("leg", fontSize=7.4, leading=9, textColor=GRIS,
              alignment=TA_JUSTIFY, spaceBefore=2, spaceAfter=7),
    "tab": st("tab", fontSize=7.6, leading=9.2, alignment=TA_CENTER),
    "tabg": st("tabg", fontSize=7.6, leading=9.2),
    "ref": st("ref", fontSize=7.6, leading=9.4, leftIndent=7,
              firstLineIndent=-7, spaceAfter=2.5),
}


def P(txt, style="p"): return Paragraph(txt, S[style])


def tableau(donnees, largeurs, entete=True, aligne_gauche=(0,)):
    lignes = []
    for i, r in enumerate(donnees):
        lignes.append([Paragraph(c, S["tabg" if j in aligne_gauche
                                      else "tab"]) for j, c in enumerate(r)])
    t = Table(lignes, colWidths=largeurs, hAlign="LEFT")
    cmd = [("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
           ("TOPPADDING", (0, 0), (-1, -1), 2.2),
           ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
           ("LEFTPADDING", (0, 0), (-1, -1), 3),
           ("RIGHTPADDING", (0, 0), (-1, -1), 3),
           ("LINEABOVE", (0, 0), (-1, 0), .8, NOIR),
           ("LINEBELOW", (0, -1), (-1, -1), .8, NOIR)]
    if entete:
        cmd += [("LINEBELOW", (0, 0), (-1, 0), .5, NOIR),
                ("FONTNAME", (0, 0), (-1, 0), "Times-Bold")]
    t.setStyle(TableStyle(cmd))
    return t


def bloc_tableau(donnees, largeurs, legende, **kw):
    """tableau + legende, solidaires : un saut de colonne au milieu d'un
    tableau le rend illisible"""
    return KeepTogether([tableau(donnees, largeurs, **kw), P(legende, "leg")])


def figure(fichier, largeur, legende):
    from PIL import Image as PILImage
    p = os.path.join(OUT, fichier)
    w, h = PILImage.open(p).size
    return [Image(p, width=largeur, height=largeur*h/w), P(legende, "leg")]


# ------------------------------------------------------------------ gabarit
def pied(canvas, doc):
    canvas.saveState()
    canvas.setFont("Times-Roman", 7.5)
    canvas.setFillColor(GRIS)
    canvas.drawCentredString(LARG/2, 10*mm, str(canvas.getPageNumber()))
    canvas.setFont("Times-Italic", 7)
    canvas.drawString(MARGE, 10*mm, "Datation dendrochronologique — Périgord, "
                      "24480")
    canvas.setStrokeColor(FILET); canvas.setLineWidth(.4)
    canvas.line(MARGE, 13.5*mm, LARG-MARGE, 13.5*mm)
    canvas.restoreState()


doc = BaseDocTemplate(PDF, pagesize=A4, title=TITRE, author=AUTEUR,
                      subject=SOUSTITRE,
                      leftMargin=MARGE, rightMargin=MARGE,
                      topMargin=15*mm, bottomMargin=17*mm)

H_BANDEAU = 82*mm
f_titre = Frame(MARGE, HAUT-15*mm-H_BANDEAU, LARG-2*MARGE, H_BANDEAU,
                id="bandeau", leftPadding=0, rightPadding=0,
                topPadding=0, bottomPadding=0)
h1 = HAUT-15*mm-H_BANDEAU-17*mm
f_g1 = Frame(MARGE, 17*mm, COL, h1, id="g1", leftPadding=0, rightPadding=0,
             topPadding=0, bottomPadding=0)
f_d1 = Frame(MARGE+COL+GOUT, 17*mm, COL, h1, id="d1", leftPadding=0,
             rightPadding=0, topPadding=0, bottomPadding=0)
h2 = HAUT-15*mm-17*mm
f_g = Frame(MARGE, 17*mm, COL, h2, id="g", leftPadding=0, rightPadding=0,
            topPadding=0, bottomPadding=0)
f_d = Frame(MARGE+COL+GOUT, 17*mm, COL, h2, id="d", leftPadding=0,
            rightPadding=0, topPadding=0, bottomPadding=0)
doc.addPageTemplates([
    PageTemplate(id="p1", frames=[f_titre, f_g1, f_d1], onPage=pied),
    PageTemplate(id="pn", frames=[f_g, f_d], onPage=pied)])

# ------------------------------------------------------------------ contenu
E = []
E += [P(TITRE, "titre"), P(SOUSTITRE, "soustitre"),
      P(AUTEUR, "auteur"), P(COURRIEL, "courriel")]

E += [P("Résumé", "resume_t"), P(
    "Quatre poutres de chêne d'une bâtisse du Périgord (Dordogne, 24480) ont "
    "été photographiées puis mesurées afin d'en dater la charpente. Deux "
    "d'entre elles se sont révélées indatables, pour des raisons distinctes "
    "et instructives : surface détruite à la tronçonneuse pour l'une, série "
    "trop courte et croissance trop rapide pour l'autre. Les deux autres, "
    "situées dans deux corps de bâtiment différents et mesurées séparément, "
    "donnent la même année de dernier cerne mesuré : 1439. Le calage a été "
    "établi sur le référentiel de chêne du Lot, dont les sites se trouvent "
    "entre 32 et 95 km du chantier. L'apport décisif est le moyennage de "
    "trois rayons sur la seconde poutre : la proportion de séries de "
    "substitution atteignant un score équivalent chute de 38,6 % à 4,8 %. "
    "La fiabilité de la méthode, mesurée par validation croisée sur le "
    "référentiel lui-même, est de 52 % à 35 cernes et 75 % à 74 cernes. "
    "L'abattage est estimé au troisième quart du XV<super>e</super> siècle, "
    "vers 1455. Ce résultat est présenté avec ses réserves : séries courtes, "
    "profondeur inégale du référentiel, aubier non caractérisé.", "resume"),
    P("Mots-clés", "resume_t"),
    P("dendrochronologie ; chêne ; charpente ; Périgord ; Quercy ; "
      "interdatation ; Gleichläufigkeit ; validation croisée", "resume")]

E = [NextPageTemplate("pn")]+E+[FrameBreak()]

E += [P("1. Introduction", "h1"), P(
    "La largeur des cernes d'un arbre dépend des conditions de croissance de "
    "l'année : pluviométrie, température, durée de la saison végétative. Les "
    "fluctuations du climat laissent ainsi une marque durable dans le bois. "
    "Parce que tous les arbres d'une même région subissent les mêmes années, "
    "leurs suites de largeurs varient de concert, sans être identiques. Une "
    "série de cernes se comporte dès lors comme une signature temporelle que "
    "l'on peut confronter à un référentiel calé sur les années réelles.",
    "p0"), P(
    "Cette étude porte sur une bâtisse de Dordogne comportant un corps du "
    "XVII<super>e</super> siècle et un corps daté du XII<super>e</super> ou "
    "XIII<super>e</super>. Quatre poutres de chêne y ont été échantillonnées. "
    "L'objectif était double : obtenir une datation, et mesurer honnêtement "
    "ce que vaut une telle datation conduite hors laboratoire, à partir de "
    "photographies et d'un référentiel public.")]

E += [P("2. Matériel et méthodes", "h1"),
      P("2.1. Échantillonnage et prise de vue", "h2"), P(
    "Sur chaque poutre, un rayon a été poncé au grain fin de la moelle vers "
    "l'écorce. Quatre photographies ont été prises appareil fixé sur pied : "
    "une avec une règle posée le long du rayon, pour l'échelle, et trois "
    "sous éclairages rasants de directions différentes. Un éclairage rasant "
    "révèle les cernes par leur relief ; leur combinaison permet de lire "
    "l'ensemble du rayon, y compris les zones qu'une lumière unique "
    "surexpose.", "p0"), P(
    "Les vues sont recalées par corrélation de phase, puis fusionnées sans "
    "couture : l'éclairage de fond est la moyenne des vues, tandis que le "
    "détail est prélevé sur la vue localement la plus nette, avec des poids "
    "progressifs. La vue portant la règle est exclue de la fusion, son "
    "réglet très contrasté se plaquant sinon sur le bois."), P(
    "Le rayon est ensuite déroulé en une bande droite. Les limites de cernes "
    "y sont pré-détectées automatiquement, puis systématiquement corrigées à "
    "la main. Le chêne étant à zones poreuses, la rangée de gros vaisseaux "
    "du bois de printemps apparaît sombre sur une surface poncée, tandis que "
    "le bois dense de fin d'été de l'année précédente apparaît clair : le "
    "marqueur est posé à la fin de cette zone claire, là où le bois "
    "s'assombrit. Les cernes incertains sont signalés comme tels ; la "
    "procédure de datation teste alors toutes les combinaisons de leur "
    "retrait.")]

E += [KeepTogether(figure("papier_fig1_poutres.jpg", COL,
            "<b>Figure 1.</b> Les deux poutres datées, avec les rayons "
            "mesurés. Cercle creux : la moelle. Disque plein : l'extrémité "
            "du rayon mesuré. Les trois rayons de la poutre 4 partent du "
            "même centre dans des directions distinctes."))]

E += [P("2.2. Référentiel", "h2"), P(
    "Le calage s'appuie sur 271 chronologies de chêne du Lot couvrant "
    "1013–1893, mesurées par C. Perrault et O. Girardclos (laboratoire "
    "CEDRE, Besançon) pour l'Inventaire général du patrimoine culturel de "
    "la Région Midi-Pyrénées [1]. Les 27 chantiers se répartissent dans un "
    "rayon de 53 km autour de Cahors ; vus depuis la bâtisse étudiée, ils "
    "se situent entre 32 et 95 km, la médiane étant à 60 km. Le Quercy et "
    "le Périgord partagent le même climat océanique dégradé et ne sont "
    "séparés par aucune barrière : le signal climatique y est commun.",
    "p0")]

E += [P("2.3. Indexation et mesures d'accord", "h2"), P(
    "Les largeurs brutes ne sont pas comparables directement : un arbre "
    "jeune produit des cernes larges, un arbre âgé des cernes étroits, "
    "indépendamment du climat. Les séries sont donc indexées par la "
    "différence première du logarithme des largeurs, notée ici "
    "<i>diflog</i>, qui exprime la variation relative d'une année à la "
    "suivante et élimine la tendance d'âge. Cet indice a été retenu après "
    "comparaison avec quatre autres formulations par validation croisée sur "
    "le référentiel.", "p0"), P(
    "L'accord entre deux séries est mesuré par le <i>t</i> de "
    "Baillie-Pilcher [2], seuil usuel 3,5, et par la Gleichläufigkeit, "
    "pourcentage d'années évoluant dans le même sens, seuil usuel 62 %."), P(
    "Le critère de calage retenu n'est pas le <i>t</i> maximal mais le "
    "<b>nombre de chronologies concordantes</b> à une même position. Sur une "
    "série courte, un <i>t</i> élevé isolé survient fréquemment par hasard : "
    "en confrontant 850 positions à 271 chronologies, une valeur élevée "
    "finit toujours par apparaître. Exiger l'accord simultané de plusieurs "
    "arbres d'origines distinctes écarte cet artefact.")]

E += [P("2.4. Mesure du risque de fausse datation", "h2"), P(
    "Deux contrôles quantitatifs accompagnent chaque datation.", "p0"), P(
    "Le premier repose sur des <b>séries de substitution</b> : le spectre de "
    "la série mesurée est conservé — donc son allure de croissance et son "
    "autocorrélation — mais les phases sont randomisées, ce qui détruit tout "
    "calage authentique. Ces séries sont datées par la même procédure, et "
    "l'on compte la proportion atteignant un score au moins égal à celui de "
    "la série réelle."), P(
    "Le second est une <b>validation croisée</b> : des segments de longueur "
    "donnée sont prélevés dans le référentiel lui-même, puis redatés après "
    "exclusion de l'intégralité du site dont ils proviennent. La proportion "
    "de datations correctes à ±1 an fournit une estimation directe de la "
    "fiabilité pour cette longueur de série.")]

E += [P("3. Résultats", "h1"),
      P("3.1. Deux échecs", "h2"), P(
    "La poutre 1 avait été débitée à la tronçonneuse. Les stries de chaîne "
    "imitent des cernes réguliers et effacent les vrais : aucune "
    "périodicité radiale ni continuité angulaire n'est décelable. Un "
    "détecteur de cernes par réseau de neurones confirme ce diagnostic, ses "
    "réponses ne présentant aucune organisation concentrique.", "p0"), P(
    "La poutre 2 ne comptait qu'une quarantaine de cernes de 3,8 à 5 mm : "
    "série trop courte, et arbre à croissance rapide, donc mauvais "
    "enregistreur du climat régional. C'est également sur cette pièce qu'une "
    "erreur de lecture a été commise puis corrigée, les rayons ligneux du "
    "chêne ayant d'abord été comptés comme des cernes.")]

E += [P("3.2. Séries mesurées", "h2"), P(
    "Les deux poutres suivantes ont livré des séries exploitables. La "
    "poutre 3, à croissance lente (1,24 mm par cerne en moyenne), a fourni "
    "deux rayons de 73 et 74 cernes. La poutre 4, à croissance plus rapide "
    "(3,55 mm), a fourni trois rayons de 35, 31 et 34 cernes.", "p0")]

E += figure("papier_fig2_series.png", COL,
            "<b>Figure 2.</b> Largeurs de cernes mesurées, depuis la moelle. "
            "En noir, la série moyenne après alignement des rayons.")

E += [P("3.3. Cohérence entre rayons", "h2"), P(
    "L'accord entre rayons d'un même tronc contrôle le comptage. Sur la "
    "poutre 4, les trois corrélations sont significatives au seuil de 5 %, "
    "et surtout les décalages se referment : 6 − 2 = 4, valeur mesurée "
    "indépendamment sur la troisième paire (tableau 1). Trois lectures "
    "séparées sans contradiction.", "p0")]

E += [bloc_tableau([["paire", "r", "décalage", "seuil 5 %"],
                    ["R1–R2", "0,505", "6", "0,40"],
                    ["R1–R3", "0,655", "2", "0,37"],
                    ["R2–R3", "0,519", "−4", "0,39"]],
                   [COL*.26, COL*.24, COL*.26, COL*.24],
                   "<b>Tableau 1.</b> Accord entre les trois rayons de la "
                   "poutre 4. Le décalage exprime le nombre de cernes "
                   "séparant les départs de deux rayons.")]

E += [P("3.4. Datation", "h2"), P(
    "La poutre 3 se cale sur 1439 pour son second rayon, dans tout le "
    "domaine de recouvrement minimal validé (45 à 55 ans), avec deux "
    "chronologies concordantes, une Gleichläufigkeit de 64,5 % et un "
    "<i>t</i> maximal de 4,15. Son premier rayon, pris isolément, ne fournit "
    "aucun calage stable.", "p0"), P(
    "La poutre 4 se cale également sur 1439. L'effet du moyennage y est "
    "déterminant (tableau 2) : le score double, le nombre de concordances "
    "passe de 6 à 9, et surtout la proportion de séries de substitution "
    "atteignant un score équivalent chute de 38,6 % à 4,8 %. Pris "
    "isolément, deux des trois rayons proposent 1441 et 1482 ; la moyenne "
    "écarte cette dernière hypothèse avec une avance de 7,3 contre 1,9.")]

E += [bloc_tableau([["", "un rayon", "moyenne des trois"],
               ["année", "1439", "1439"],
               ["score", "5,7", "12,6"],
               ["concordances", "6", "9"],
               ["Gleichläufigkeit", "66,4 %", "70,8 %"],
               ["<i>t</i> maximal", "4,58", "7,07"],
               ["avance sur la 2<super>e</super>", "1,6", "7,3"],
               ["score par hasard", "38,6 %", "4,8 %"]],
                   [COL*.40, COL*.28, COL*.32],
                   "<b>Tableau 2.</b> Poutre 4 : apport du moyennage de "
                   "trois rayons. La dernière ligne donne la proportion de "
                   "400 séries de substitution atteignant un score au moins "
                   "égal.")]

E += figure("papier_fig3_datation.png", COL,
            "<b>Figure 3.</b> (a) Score de calage de la série moyenne de la "
            "poutre 4 sur l'ensemble du référentiel ; le maximum tombe en "
            "1439. (b) Superposition de la série mesurée et de la "
            "chronologie la plus concordante, en indices base 100.")

E += [P(
    "Neuf chronologies concordent au calage retenu. Les cinq premières "
    "proviennent de Cahors et Cabrerets, à 60 et 62 km de la bâtisse "
    "(tableau 3).", "p0")]

E += [bloc_tableau([["<i>t</i>", "GLK", "chronologie"],
               ["7,07", "62,1 %", "CDOM.4 — Cahors"],
               ["5,84", "81,8 %", "C.AR.8 — Cahors"],
               ["4,87", "73,3 %", "C.AR.18 — Cahors"],
               ["4,28", "78,8 %", "C.AR.15 — Cahors"],
               ["3,93", "69,7 %", "Cabrerets, château"]],
                   [COL*.18, COL*.22, COL*.60],
                   "<b>Tableau 3.</b> Chronologies du Lot concordant avec "
                   "la série moyenne de la poutre 4 au calage 1439.",
                   aligne_gauche=(2,))]

E += [P("3.5. Estimation de l'abattage", "h2"), P(
    "Le rayon R2 de la poutre 4 atteint le bord du bois, 1,3 mm au-delà du "
    "dernier cerne mesuré ; le dernier cerne conservé se situe donc vers "
    "1441. L'aubier du chêne français comptant 4 à 34 cernes, de médiane 15, "
    "l'abattage est estimé entre 1445 et 1475, le plus probablement vers "
    "1456 — soit le troisième quart du XV<super>e</super> siècle.", "p0")]

E += [P("4. Discussion : limites et réserves", "h1"),
      P("4.1. Longueur des séries", "h2"), P(
    "C'est la limite principale. La validation croisée conduite sur le "
    "référentiel donne 52 % de datations correctes à ±1 an pour des segments "
    "de 35 cernes (60 segments testés) et 75 % pour 74 cernes (40 segments). "
    "À 35 cernes, le résultat est à peine meilleur qu'un tirage à pile ou "
    "face, ce qui justifie l'insistance sur le moyennage des rayons. Les "
    "laboratoires exigent usuellement 50 cernes au minimum.", "p0")]

E += [P("4.2. Profondeur inégale du référentiel", "h2"), P(
    "Le référentiel n'est pas également fourni sur toute sa durée : jusqu'à "
    "115 chronologies couvrent les années 1400–1440, contre 12 en médiane "
    "sur l'ensemble de la période. Les époques bien documentées attirent "
    "mécaniquement les concordances. Les séries de substitution tombent à "
    "±2 ans de 1439 dans 4,2 % des cas, contre 0,6 % attendus d'un hasard "
    "uniforme. La convergence des deux poutres sur la même année doit être "
    "lue avec cette réserve, qui n'est cependant pas de nature à l'annuler.",
    "p0")]

E += [P("4.3. Aubier non caractérisé", "h2"), P(
    "Rien n'établit que le bord de bois atteint par R2 corresponde à de "
    "l'aubier. Si l'aubier est complet, voire si subsiste une trace "
    "d'écorce, l'abattage se resserre vers 1445–1450. S'il a été éliminé à "
    "l'équarrissage, seul un terminus post quem subsiste, sans limite "
    "supérieure. Cette observation, qui reste à faire sur la pièce, est la "
    "seule susceptible de resserrer nettement le résultat.", "p0")]

E += [P("4.4. Portée du résultat", "h2"), P(
    "Dater le bois n'est pas dater le bâtiment. Un abattage du milieu du "
    "XV<super>e</super> siècle dans une bâtisse dont deux corps sont "
    "attribués au XVII<super>e</super> et au XII<super>e</super>–"
    "XIII<super>e</super> siècle suggère une phase intermédiaire ou une "
    "reprise de couverture, hypothèse compatible avec le contexte régional : "
    "la bataille de Castillon, qui clôt la guerre de Cent Ans, se déroule en "
    "1453 à 40 km de là, et les reprises de charpente sont nombreuses en "
    "Périgord dans les décennies suivantes. Un remploi de bois plus ancien "
    "reste néanmoins possible.", "p0")]

E += [P("5. Conclusion", "h1"), P(
    "Deux poutres de deux corps de bâtiment distincts, mesurées séparément, "
    "convergent sur 1439 comme année du dernier cerne mesuré, ce qui oriente "
    "vers une campagne de charpente unique ou un lot de bois commun, avec un "
    "abattage vers 1455. La confiance accordée à ce résultat est estimée à "
    "deux chances sur trois : nettement supérieure au hasard, inférieure à "
    "celle d'une datation de laboratoire.", "p0"), P(
    "L'enseignement méthodologique principal est l'apport du moyennage de "
    "plusieurs rayons. Sur la poutre 4, un rayon isolé produisait un score "
    "que près de 40 % de séries aléatoires égalaient ; la moyenne de trois "
    "rayons ramène cette proportion sous 5 %. La cohérence des décalages "
    "entre rayons fournit en outre un contrôle du comptage indépendant de "
    "toute datation."), P(
    "L'ensemble des mesures, des scripts et du référentiel est publié sous "
    "licence libre [3], afin que ces résultats puissent être vérifiés et la "
    "méthode réemployée.")]

E += [P("Remerciements", "h1"), P(
    "Les chronologies de référence sont dues à Christophe Perrault et "
    "Olivier Girardclos (CEDRE, Besançon), qui les ont établies pour "
    "l'Inventaire général du patrimoine culturel de la Région "
    "Midi-Pyrénées, et qui les diffusent en données publiques.", "p0")]

E += [P("Références", "h1"),
      P("[1] Perrault C., Girardclos O. — <i>Chronologies de chêne du Lot</i>, "
        "laboratoire CEDRE, Besançon, pour l'Inventaire général du "
        "patrimoine culturel, Région Midi-Pyrénées. Données publiques, "
        "format TRiDaS. patrimoines.midipyrenees.fr", "ref"),
      P("[2] Baillie M.G.L., Pilcher J.R. — « A simple crossdating program "
        "for tree-ring research », <i>Tree-Ring Bulletin</i>, 33, 1973, "
        "p. 7–14.", "ref"),
      P("[3] Dépôt public du présent travail : code, mesures de cernes et "
        "référentiel. github.com/n1c1-1/Dendrochronologie", "ref")]

doc.build(E)
print("->", os.path.relpath(PDF, RACINE))
print(f"   {os.path.getsize(PDF)/1024:.0f} Ko")
