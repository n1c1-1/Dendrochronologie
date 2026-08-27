# Guide de la datation par les cernes

Ce document explique la dendrochronologie, ce que valent les référentiels
fournis avec ce dépôt, et comment installer puis utiliser l'outil. Aucune
connaissance préalable n'est supposée.

**Sommaire**

1. [Ce qu'est la dendrochronologie](#1-ce-quest-la-dendrochronologie)
2. [Comment ça marche vraiment](#2-comment-ça-marche-vraiment)
3. [Les limites](#3-les-limites-ce-que-la-méthode-ne-peut-pas-faire)
4. [Les référentiels fournis](#4-les-référentiels-fournis)
5. [Installation](#5-installation)
6. [Utiliser l'outil](#6-utiliser-loutil)
7. [Lire un résultat](#7-lire-un-résultat)

---

## 1. Ce qu'est la dendrochronologie

Un chêne fabrique un cerne par an. Large les bonnes années, étroit les
mauvaises. Un tronc coupé porte donc, écrite dans son bois, la suite des
saisons qu'il a vécues.

L'idée décisive tient en une phrase : **tous les chênes d'une même région
vivent les mêmes années**. Un été de sécheresse marque tous les arbres du
canton. Leurs suites de cernes ne sont pas identiques — chaque arbre a son
sol, sa lumière, ses voisins — mais elles montent et descendent ensemble.

Cette suite de largeurs se comporte alors comme un code-barres. Si l'on
dispose d'un référentiel calé sur les années réelles, construit à partir de
bois dont on connaît les dates, on peut faire glisser le code-barres d'une
poutre inconnue le long du référentiel jusqu'à trouver la position où les
deux coïncident. Cette position **donne l'année de chaque cerne**.

C'est la seule méthode de datation archéologique qui atteigne l'année exacte.
Le carbone 14, à côté, donne une fourchette de plusieurs décennies.

### Du dernier cerne à la date d'abattage

Trouver l'année du dernier cerne mesuré ne suffit pas : entre ce cerne et la
date d'abattage, il manque en général du bois.

- **L'aubier** est la zone claire et tendre à l'extérieur du tronc, encore
  vivante quand l'arbre est coupé. Les charpentiers l'enlevaient souvent : il
  pourrit et attire les insectes. En France, un chêne en porte **4 à 34
  cernes, médiane 15**.
- **L'écorce**, si elle subsiste quelque part, signifie que le dernier cerne
  présent est le dernier de la vie de l'arbre : la date d'abattage est alors
  exacte à l'année, et même à la saison.

D'où trois niveaux de réponse, du plus fort au plus faible :

| ce qu'on observe sur la pièce | ce qu'on peut dire |
|---|---|
| écorce conservée | abattage à l'année près |
| aubier complet | abattage à quelques années près |
| aubier partiel | fourchette : dernier cerne + 4 à + 34 ans |
| aubier enlevé à l'équarrissage | **terminus post quem** seulement : l'abattage est postérieur, sans limite haute connue |

Et l'abattage n'est pas la construction : le bois de charpente était mis en
œuvre vert, dans l'année ou les deux ans. Un bois réemployé, en revanche,
peut être bien plus vieux que le mur qui le porte.

---

## 2. Comment ça marche vraiment

### On ne compare pas les largeurs brutes

Un jeune arbre fait des cernes larges, un vieil arbre des cernes étroits :
c'est la tendance d'âge, et elle n'a rien à voir avec le climat. Si on
comparait les largeurs telles quelles, on comparerait surtout des âges.

On **indexe** donc la série pour ne garder que la variation d'une année à
l'autre. Ce dépôt utilise l'indice `diflog` : la différence première du
logarithme des largeurs. Autrement dit, de combien de pour cent le cerne
a-t-il changé par rapport au précédent. La tendance d'âge, lente, disparaît ;
le signal climatique, rapide, reste.

Cet indice a été retenu après comparaison avec quatre autres (Baillie-Pilcher,
spline, ratio sur 5 ans) par validation croisée sur le référentiel : c'est
celui qui date juste le plus souvent.

### Deux mesures d'accord

À chaque position d'essai, on mesure la ressemblance de deux façons
complémentaires :

- le ***t* de Baillie-Pilcher**, une corrélation transformée pour tenir
  compte du nombre d'années comparées. On considère traditionnellement
  qu'un *t* de 3,5 est un seuil de significativité ;
- la **Gleichläufigkeit** (« marche parallèle », abrégée GLK), le pourcentage
  d'années où les deux séries évoluent dans le même sens, à la hausse ou à la
  baisse. Au-dessus de 62 %, l'accord est jugé significatif.

### On compte les concordances plutôt que de chercher le meilleur *t*

C'est le point où beaucoup de datations amateur dérapent, et ce dépôt en a
fait l'expérience. Sur une série courte, **un *t* élevé isolé se produit très
souvent par hasard** : en essayant 850 positions contre 271 séries de
référence, on finit toujours par trouver un beau chiffre quelque part.

La parade est de demander qu'**un même calage fasse concorder plusieurs
séries de référence à la fois**. Une bonne position n'est pas celle qui donne
le meilleur *t*, c'est celle où plusieurs arbres d'origines différentes
tombent d'accord ensemble.

### Plusieurs rayons valent bien mieux qu'un

Mesurer plusieurs rayons du même tronc n'est pas une précaution
bureaucratique, c'est ce qui fait basculer un résultat.

D'abord parce que leur accord **contrôle le comptage**. Les décalages entre
paires doivent se refermer : si le rayon A est décalé de 6 cernes par rapport
à B, et de 2 par rapport à C, alors B et C doivent être décalés de 4. Un
triangle qui ne se referme pas signale un cerne oublié ou compté en double.

Ensuite parce que la moyenne annule le bruit de lecture propre à chaque
rayon. Sur la poutre 4 de ce projet, l'effet est spectaculaire :

| | un rayon | moyenne de trois |
|---|---|---|
| *t* maximal | 4,58 | **7,07** |
| séries concordantes | 6 | **9** |
| score atteint par pur hasard | **38,6 %** | **4,8 %** |

Le rayon isolé ne prouvait rien. Les trois ensemble, si.

### Vérifier que ce n'est pas du hasard

L'outil fabrique des **séries de substitution** : on garde le spectre de la
série mesurée — donc son allure de croissance, son autocorrélation — mais on
détruit tout calage possible en randomisant les phases. On date ces fausses
séries par la même méthode et on regarde combien font aussi bien que la vraie.

Si 40 % du hasard fait aussi bien, le résultat ne vaut rien. Si 5 % y
arrivent, il commence à valoir quelque chose. **C'est cette mesure, et non le
*t*, qui dit ce que vaut une datation.**

---

## 3. Les limites : ce que la méthode ne peut pas faire

Elles sont nombreuses et il vaut mieux les connaître avant de scier une
poutre.

### Il faut assez de cernes

C'est la limite principale. En dessous de 50 cernes, la datation devient
hasardeuse ; en dessous de 30, elle est illusoire. Ce dépôt l'a mesuré plutôt
que supposé, en faisant redater des morceaux prélevés dans le référentiel
lui-même, site d'origine exclu :

| longueur de la série | datations justes à ±1 an |
|---|---|
| 35 cernes | **52 %** |
| 74 cernes | **75 %** |

À 35 cernes, c'est à peine mieux que pile ou face. Les laboratoires exigent
en général **50 cernes minimum**, et préfèrent 80.

### Il faut que le bois soit lisible

Une surface de tronçonneuse détruit le signal : les stries de la chaîne
imitent des cernes et les vrais cernes disparaissent. Il faut une coupe
**poncée**, au grain fin, perpendiculaire à l'axe. Sur ce projet, la première
poutre a été déclarée indatable pour cette seule raison.

Attention aussi aux **rayons ligneux** du chêne, ces lignes claires
radiales — perpendiculaires aux cernes. Les prendre pour des cernes fait
compter le double. C'est une erreur de débutant, et elle a été commise ici.

### Il faut que l'arbre ait poussé lentement

Un chêne de haie, poussé vite et seul, réagit surtout à son voisinage
immédiat, pas au climat régional : son signal est pauvre. Les arbres de
futaie, en concurrence, sont les meilleurs enregistreurs. La deuxième poutre
de ce projet, 40 cernes à 4 mm, était indatable pour cette raison autant que
par sa brièveté.

### Certains cernes manquent ou trompent

- **Cerne absent** : une année assez mauvaise pour que l'arbre ne forme rien
  du tout sur ce rayon-là. Décale tout le comptage d'un an.
- **Faux cerne** : un arrêt de croissance en cours d'été, suivi d'une reprise,
  qui imite une limite de cerne.
- **Bois de réaction**, nœuds, blessures : localement, la croissance ne suit
  plus le climat.

C'est encore une raison de mesurer plusieurs rayons : un cerne absent sur
l'un est presque toujours présent sur l'autre.

### La portée géographique est limitée

Le signal étant climatique, il est **régional**. Une chronologie du Lot ne
date pas une charpente alsacienne. En pratique, on cherche un référentiel de
la même zone climatique, à quelques centaines de kilomètres au plus, sans
barrière majeure — massif montagneux, façade maritime contre continent.

Ce point est développé au chapitre suivant, car c'est là que se joue la
qualité d'une datation amateur.

### La profondeur du référentiel crée des mirages

Un référentiel n'est pas également fourni sur toute sa durée. Celui du Lot
compte **jusqu'à 115 séries vers 1426, contre 12 en médiane** sur l'ensemble
de la période. Les époques bien couvertes attirent mécaniquement les
concordances : le hasard y tombe plus souvent qu'ailleurs.

Sur ce projet, une série de substitution tombe à ±2 ans de 1439 dans 4 % des
cas, contre 0,6 % si le hasard était uniforme. C'est une réserve permanente
qu'il faut énoncer avec le résultat, pas la cacher.

### Ce qu'une date ne dit pas

Dater le bois n'est pas dater le bâtiment. Un remploi, une reprise de
charpente, une poutre achetée d'occasion : autant de raisons pour qu'un bois
du XVe siècle se trouve dans un mur du XVIIe. La date est un fait ; son
interprétation demande le bâti.

---

## 4. Les référentiels fournis

### 46DENDRO — chênes du Lot

**271 séries de chêne, 1013 – 1893.** C'est le référentiel de travail de ce
dépôt, dans `referentiel/46DENDRO/`.

> Mesurées par **Christophe Perrault** (27 chantiers) et **Olivier
> Girardclos** (12 chantiers), laboratoire **CEDRE, Besançon**, pour
> l'**Inventaire général du patrimoine culturel de la Région
> Midi-Pyrénées**.

Les métadonnées TRiDaS livrées avec les données portent la mention :

> « Merci de citer les auteurs. Données publiques, justification de la
> construction et de la datation des chronologies sur
> patrimoines.midipyrenees.fr »

Ces données sont donc redistribuées ici, et **la citation est due** à tout
réutilisateur. Le détail chantier par chantier, avec les liens vers les
notices d'inventaire, est dans
[referentiel/SOURCES.md](referentiel/SOURCES.md).

Les chantiers sont principalement des maisons et immeubles de Cahors, plus
des granges à charpente « cruck » du Quercy et le château de Cabrerets.

#### Jusqu'où ce référentiel est-il valable ?

C'est la question à se poser avant toute datation. Pour la bâtisse de ce
projet, au Buisson-de-Cadouin (Dordogne, 24480), les 27 sites du référentiel
sont à :

| | distance |
|---|---|
| le plus proche (Salviac) | **32 km** |
| médiane | **60 km** |
| le plus loin | **95 km** |

C'est très favorable. Le Quercy et le Périgord partagent le même climat
océanique dégradé, les mêmes sols calcaires, sans barrière entre eux. À ces
distances, le signal des chênes est le même.

Ordres de grandeur généraux, à moduler selon le relief :

| distance au référentiel | ce qu'on peut en attendre |
|---|---|
| moins de 100 km, même climat | conditions idéales |
| 100 à 300 km, même zone climatique | utilisable, corrélations un peu plus faibles |
| 300 à 600 km | à vérifier ; comparer plusieurs référentiels |
| au-delà, ou barrière climatique | ne pas dater dessus |

Une contre-épreuve a été faite sur ce projet : les chênes européens de
l'ITRDB, plus nombreux mais bien plus lointains, donnent des résultats
nettement moins bons que le Lot voisin. La proximité l'emporte sur le nombre.

**Si votre bâtisse est ailleurs en France**, ce référentiel ne conviendra
probablement pas. Cherchez une chronologie régionale : l'Inventaire général
du patrimoine de votre région, le laboratoire CEDRE, ou l'ITRDB pour les
grandes chronologies nationales.

### referentiel_itrdb — comparaison

Séries de chêne européen de l'*International Tree-Ring Data Bank*
(**NOAA / NCEI, domaine public**). Elles n'ont servi qu'à vérifier que le
référentiel du Lot restait le plus pertinent.
<https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring>

### referentiel_lot — export dérivé

`lot46_QU.rwl` est le même corpus réécrit au **format Tucson**, standard
international lisible par COFECHA, dplR, TSAP. Produit par
`analyse/06_export_rwl.py`. Mêmes auteurs, même demande de citation.

---

## 5. Installation

### Ce qu'il faut

- **Python 3.10 ou plus** — <https://www.python.org/downloads/>
  Sous Windows, cochez « Add Python to PATH » à l'installation.
- Environ **200 Mo** d'espace, plus la place pour vos photos.

### Les bibliothèques

```bash
pip install numpy scipy matplotlib pillow
```

Ces quatre-là suffisent pour la datation et pour l'interface si vos photos
sont en JPEG. Deux ajouts selon vos besoins :

```bash
pip install rawpy          # pour lire les fichiers RAW (.ARW, .CR2, .NEF...)
pip install scikit-image   # pour le recalage automatique des vues
```

`tkinter`, qui porte l'interface, est fourni avec Python sous Windows et
macOS. Sous Linux : `sudo apt install python3-tk`.

### Vérifier que tout fonctionne

```bash
python analyse/test_dendro.py
```

Vous devez lire `22 tests passes, 0 echecs`. Ces tests utilisent un corpus
synthétique versionné, ils fonctionnent donc même sans le vrai référentiel.

Parmi eux, un test vérifie que la formule qui convertit une position de
calage en année redonne exactement la date déclarée par chacune des 271
séries du référentiel. C'est ce qui garantit qu'un résultat n'est pas décalé
d'un an — une erreur qui s'était effectivement glissée dans les premières
versions.

### Si vous déplacez le référentiel

Le corpus est cherché dans `referentiel/46DENDRO/`. Pour le mettre ailleurs :

```bash
# Windows
set DENDRO_CORPUS=D:\mes-donnees\46DENDRO
# Linux, macOS
export DENDRO_CORPUS=/data/46DENDRO
```

---

## 6. Utiliser l'outil

### Photographier la pièce

La qualité de la datation se joue ici, bien plus que dans le code.

1. **Poncer un rayon** de la moelle vers l'écorce, au grain fin. C'est
   indispensable : sans ponçage, les cernes sont illisibles.
2. **Fixer l'appareil** sur pied, perpendiculaire à la coupe. Il ne doit plus
   bouger entre les prises.
3. **Une photo avec une règle** posée le long du rayon, pour l'échelle.
4. **Trois photos sans la règle**, avec des éclairages rasants de directions
   différentes. Un éclairage rasant révèle les cernes par leur relief ; en
   les combinant on lit partout, y compris là où une lumière seule aveugle.
5. Ranger les quatre images dans un dossier.

### Lancer l'interface

```bash
python analyse/74_gui.py
```

Elle enchaîne quatre écrans.

#### Écran 0 — le jeu d'images

« Nouveau dossier d'images… », puis désignez à la main, **vignettes à
l'appui**, quelles vues entrent dans la fusion et laquelle porte la règle.

La vue à la règle doit être **exclue de la fusion** : son réglet, très
contrasté, viendrait se plaquer sur le bois et gâcher l'image. Elle ne sert
qu'à mesurer l'échelle.

Le développement des RAW et le recalage prennent une à deux minutes. Les jeux
préparés sont mémorisés ; l'outil rouvre sur le dernier utilisé.

#### Écran 1 — le rayon et l'échelle

Deux clics sur la vue d'ensemble : **le centre de l'arbre**, puis **le bout du
rayon**.

Pour l'échelle, « Calibrer l'échelle » bascule automatiquement sur la vue à la
règle ; cliquez deux graduations et saisissez la distance réelle en
centimètres. L'appareil n'ayant pas bougé, les coordonnées sont communes aux
quatre vues.

Le sélecteur « Vue affichée » permet de comparer les éclairages à tout moment,
et le titre rappelle en permanence ce que vous regardez.

#### Écran 2 — mesurer les cernes

Le rayon est déroulé en une bande horizontale. « Auto-détection » place une
première proposition, **à corriger à la souris** : glisser pour déplacer,
clic pour ajouter, clic droit pour supprimer.

**Où placer le marqueur ?** Sur la limite de cerne, c'est-à-dire au bord
interne — côté moelle — de la bande de gros pores clairs du bois de
printemps. Le chêne est à zones poreuses : chaque printemps il fabrique une
rangée de gros vaisseaux, bien visible, qui marque le début de l'année.

Un cerne dont vous n'êtes pas sûr se marque **douteux** (double-clic). La
datation en tiendra compte en testant l'hypothèse d'un cerne en trop.

« ENREGISTRER » écrit le rayon et exporte les mesures en CSV.

**Mesurez deux ou trois rayons**, dans des directions différentes. C'est le
meilleur investissement possible : voir le tableau du chapitre 2.

#### Écran 3 — dater

« DATER » ouvre l'écran de datation.

- **Rayons à combiner** : cochez ceux à utiliser. L'outil affiche leur accord
  deux à deux, le seuil de hasard correspondant, et vérifie que les triangles
  de décalages se referment.
- **Années candidates** : les hypothèses classées, avec le score, le nombre de
  séries concordantes, la GLK, le *t* maximal et **l'avance sur l'hypothèse
  suivante** — une avance faible signale un résultat fragile.
- **Meilleurs matchs** : pour l'année sélectionnée, **quelles séries du
  référentiel concordent**, avec leur *t*, leur site et leur période. C'est ce
  qu'un dossier doit montrer.
- La **courbe** superpose votre série et la série de référence sélectionnée,
  sur l'axe des années.
- **Test de hasard** : 200 séries de substitution, une vingtaine de secondes,
  en tâche de fond. Le chiffre qui en sort est le plus important de l'écran.
- **Exporter** écrit le tableau des matchs en CSV et la figure en PNG dans
  `livrables/`.

Le **recouvrement minimal** exigé se règle en haut. 45 ans est la valeur de
travail ; une série courte oblige à descendre, ce qui augmente mécaniquement
le risque de fausse concordance. Une date qui change quand on bouge ce
réglage n'est pas une date : l'outil affiche la valeur pour plusieurs
réglages afin que vous puissiez le vérifier.

---

## 7. Lire un résultat

Quatre questions, dans cet ordre.

**1. Combien de cernes ?** En dessous de 50, considérez le résultat comme une
hypothèse, pas comme une date.

**2. Quelle avance sur la deuxième hypothèse ?** Si la meilleure année devance
à peine la suivante, deux positions se valent et vous n'avez pas tranché.

**3. Que dit le test de hasard ?** C'est la seule mesure honnête. Au-dessus de
20 %, oubliez. En dessous de 5 %, le résultat devient défendable.

**4. Les rayons se recoupent-ils ?** Si les triangles de décalages ne se
referment pas, reprenez le comptage avant toute chose.

Et une fois la date obtenue, souvenez-vous qu'elle porte sur le **dernier
cerne mesuré**. Il faut encore ajouter les cernes non mesurés, puis l'aubier,
pour parler d'abattage — voir le chapitre 1.

Formulez le résultat comme il est, pas comme vous l'espériez. Sur ce projet :
*« dernier cerne 1439, abattage probable vers 1455, deux chances sur trois
que ce soit juste »*. C'est moins satisfaisant qu'une date sèche, et c'est la
seule chose vraie.

---

## Pour aller plus loin

- **Inventaire général du patrimoine, Midi-Pyrénées** —
  <http://patrimoines.midipyrenees.fr/> : notices et rapports d'analyse des
  chantiers du référentiel.
- **ITRDB (NOAA)** —
  <https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring> :
  des milliers de chronologies mondiales.
- **Format TRiDaS** — <https://www.tridas.org/> : le standard d'échange
  utilisé par le référentiel fourni.

Les résultats obtenus sur les quatre poutres de ce projet, avec leurs
réserves, sont dans [README.md](README.md) et les fichiers `RESULTAT_*.md`.
