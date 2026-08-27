# Dendro — dater le bois par ses cernes

Outil libre de datation dendrochronologique : mesurer les cernes d'une pièce
de bois sur photographies, puis les caler sur un référentiel pour obtenir des
dates à l'année.

Tout se fait en Python, sur un ordinateur ordinaire, à partir de photos prises
à l'appareil numérique. **Un référentiel de 271 chronologies de chêne est
inclus** — voir [la base fournie](#la-base-fournie) pour ses auteurs et sa
portée géographique.

> Une étude de cas complète — quatre poutres d'une bâtisse du Périgord, avec
> ses réussites et ses échecs — est dans **[ETUDE_DE_CAS.md](ETUDE_DE_CAS.md)**.

---

## Ce que fait l'outil

- **développe et fusionne** les photographies : plusieurs éclairages combinés
  en une image où les cernes sont lisibles partout ;
- **déroule un rayon** de la moelle vers l'écorce en une bande droite ;
- **pré-détecte les cernes**, que vous corrigez à la souris ;
- **date la série** sur le référentiel, en donnant les années candidates, la
  liste nominative des chronologies qui concordent, et une mesure de ce que
  vaut le résultat ;
- **exporte** les mesures en CSV et au format Tucson.

**Sommaire** — [la dendrochronologie](#la-dendrochronologie-en-bref) ·
[la méthode](#comment-loutil-sy-prend) ·
[les limites](#ce-que-la-méthode-ne-peut-pas-faire) ·
[la base fournie](#la-base-fournie) · [installation](#installation) ·
[utilisation](#utilisation) · [lire un résultat](#lire-un-résultat)

---

## La dendrochronologie en bref

Un chêne fabrique un cerne par an. Large les bonnes années, étroit les
mauvaises : sa largeur dépend de la pluie, de la chaleur, de la durée de la
saison de croissance. **Les fluctuations du climat laissent donc une marque
dans la croissance de l'arbre**, et cette marque se lit en mesurant les cernes.

L'idée décisive tient en une phrase : **tous les arbres d'une même région
vivent les mêmes années**. Une sécheresse marque tous les chênes du canton.
Leurs suites de cernes ne sont pas identiques — chaque arbre a son sol, sa
lumière, ses voisins — mais elles montent et descendent ensemble.

Cette suite de largeurs se comporte alors comme un code-barres. Si l'on
dispose d'un référentiel calé sur les années réelles, construit à partir de
bois dont les dates sont connues, on fait glisser le code-barres d'une pièce
inconnue le long du référentiel jusqu'à la position où les deux coïncident.
Cette position **donne l'année de chaque cerne**.

C'est la seule méthode de datation archéologique qui atteigne l'année exacte.
Le carbone 14, à côté, donne une fourchette de plusieurs décennies.

### Du dernier cerne à la date d'abattage

Trouver l'année du dernier cerne mesuré ne suffit pas : entre ce cerne et
l'abattage, il manque en général du bois.

- **L'aubier** est la zone claire et tendre à l'extérieur du tronc, encore
  vivante quand l'arbre est coupé. Les charpentiers l'enlevaient souvent : il
  pourrit et attire les insectes. En France, un chêne en porte **4 à 34
  cernes, médiane 15**.
- **L'écorce**, si elle subsiste, signifie que le dernier cerne présent est le
  dernier de la vie de l'arbre : l'abattage est alors daté à l'année, parfois
  à la saison.

D'où quatre niveaux de réponse, du plus fort au plus faible :

| ce qu'on observe sur la pièce | ce qu'on peut dire |
|---|---|
| écorce conservée | abattage à l'année près |
| aubier complet | abattage à quelques années près |
| aubier partiel | fourchette : dernier cerne + 4 à + 34 ans |
| aubier enlevé à l'équarrissage | **terminus post quem** seulement : l'abattage est postérieur, sans limite haute |

Et l'abattage n'est pas la construction : le bois de charpente était mis en
œuvre vert, dans l'année ou les deux ans. Un bois réemployé, en revanche, peut
être bien plus vieux que le mur qui le porte.

---

## Comment l'outil s'y prend

### On ne compare pas les largeurs brutes

Un jeune arbre fait des cernes larges, un vieil arbre des cernes étroits :
c'est la tendance d'âge, et elle n'a rien à voir avec le climat. Comparer les
largeurs telles quelles reviendrait surtout à comparer des âges.

On **indexe** donc la série pour ne garder que la variation d'une année à
l'autre. L'outil utilise l'indice `diflog` : la différence première du
logarithme des largeurs, autrement dit de combien de pour cent le cerne a
changé par rapport au précédent. La tendance d'âge, lente, disparaît ; le
signal climatique, rapide, reste.

Cet indice a été retenu après comparaison avec quatre autres
(Baillie-Pilcher, spline, ratio sur 5 ans) par validation croisée sur le
référentiel : c'est celui qui date juste le plus souvent.

### Deux mesures d'accord

À chaque position d'essai, la ressemblance est mesurée de deux façons
complémentaires :

- le ***t* de Baillie-Pilcher**, une corrélation transformée pour tenir compte
  du nombre d'années comparées ; on considère traditionnellement que 3,5 est
  un seuil de significativité ;
- la **Gleichläufigkeit** (« marche parallèle », GLK), le pourcentage d'années
  où les deux séries évoluent dans le même sens ; au-dessus de 62 %, l'accord
  est jugé significatif.

### On compte les concordances plutôt que de chercher le meilleur *t*

C'est le point où les datations amateur dérapent le plus souvent. Sur une
série courte, **un *t* élevé isolé se produit très fréquemment par hasard** :
en essayant 850 positions contre 271 chronologies, on finit toujours par
trouver un beau chiffre quelque part.

La parade est d'exiger qu'**un même calage fasse concorder plusieurs
chronologies à la fois**. La bonne position n'est pas celle qui donne le
meilleur *t*, c'est celle où plusieurs arbres d'origines différentes tombent
d'accord ensemble.

### Plusieurs rayons valent bien mieux qu'un

Mesurer deux ou trois rayons du même tronc n'est pas une précaution
bureaucratique, c'est ce qui fait basculer un résultat.

D'abord parce que leur accord **contrôle le comptage**. Les décalages entre
paires doivent se refermer : si le rayon A est décalé de 6 cernes par rapport
à B, et de 2 par rapport à C, alors B et C doivent l'être de 4. Un triangle
qui ne se referme pas signale un cerne oublié ou compté deux fois. L'outil
vérifie cette cohérence et l'affiche.

Ensuite parce que la moyenne annule le bruit de lecture propre à chaque rayon.
L'effet est considérable : il n'est pas rare qu'une série indatable seule
devienne datable une fois moyennée avec deux autres.

### Vérifier que ce n'est pas du hasard

L'outil fabrique des **séries de substitution** : on conserve le spectre de la
série mesurée — donc son allure de croissance, son autocorrélation — mais on
détruit tout calage possible en randomisant les phases. Ces fausses séries
sont datées par la même méthode, et l'on compte combien font aussi bien que la
vraie.

Si 40 % du hasard fait aussi bien, le résultat ne vaut rien. Si 5 % y
arrivent, il commence à valoir quelque chose. **C'est cette mesure, et non le
*t*, qui dit ce que vaut une datation.**

---

## Ce que la méthode ne peut pas faire

### Il faut assez de cernes

C'est la limite principale. En dessous de 50 cernes la datation devient
hasardeuse, en dessous de 30 elle est illusoire. Ce n'est pas une opinion :
l'outil le mesure, en faisant redater des morceaux prélevés dans le
référentiel lui-même, site d'origine exclu.

| longueur de la série | datations justes à ±1 an |
|---|---|
| 35 cernes | **52 %** |
| 74 cernes | **75 %** |

À 35 cernes, c'est à peine mieux que pile ou face. Les laboratoires exigent en
général **50 cernes minimum**, et préfèrent 80.

### Il faut que le bois soit lisible

Une surface de tronçonneuse détruit le signal : les stries de la chaîne
imitent des cernes et les vrais cernes disparaissent. Il faut une coupe
**poncée**, au grain fin, perpendiculaire à l'axe.

Attention aussi aux **rayons ligneux** du chêne, ces lignes claires radiales,
perpendiculaires aux cernes. Les prendre pour des cernes fait compter le
double.

### Il faut que l'arbre ait poussé lentement

Un chêne de haie, poussé vite et seul, réagit surtout à son voisinage
immédiat, pas au climat régional : son signal est pauvre. Les arbres de
futaie, en concurrence, sont les meilleurs enregistreurs.

### Certains cernes manquent ou trompent

- **Cerne absent** : une année assez mauvaise pour que l'arbre ne forme rien
  sur ce rayon. Décale tout le comptage d'un an.
- **Faux cerne** : un arrêt de croissance en cours d'été, suivi d'une reprise,
  qui imite une limite de cerne.
- **Bois de réaction**, nœuds, blessures : localement, la croissance ne suit
  plus le climat.

Encore une raison de mesurer plusieurs rayons : un cerne absent sur l'un est
presque toujours présent sur l'autre.

### La portée géographique est limitée

Le signal étant climatique, il est **régional**. Une chronologie du Quercy ne
date pas une charpente alsacienne. Voir [la base fournie](#la-base-fournie).

### La profondeur du référentiel crée des mirages

Un référentiel n'est pas également fourni sur toute sa durée. Les époques bien
couvertes attirent mécaniquement les concordances : le hasard y tombe plus
souvent qu'ailleurs. C'est une réserve à énoncer avec le résultat, pas à
cacher — l'outil affiche le nombre de chronologies couvrantes à chaque calage.

### Ce qu'une date ne dit pas

Dater le bois n'est pas dater le bâtiment. Un remploi, une reprise de
charpente, une poutre achetée d'occasion : autant de raisons pour qu'un bois
ancien se trouve dans un mur récent. La date est un fait ; son interprétation
demande le bâti.

---

## La base fournie

### 46DENDRO — chênes du Lot

**271 chronologies de chêne, 1013 – 1893**, dans `referentiel/46DENDRO/`.

> Mesurées par **Christophe Perrault** (27 chantiers) et **Olivier
> Girardclos** (12 chantiers), laboratoire **CEDRE, Besançon**, pour
> l'**Inventaire général du patrimoine culturel de la Région Midi-Pyrénées**.

Les métadonnées TRiDaS livrées avec les données portent la mention :

> « Merci de citer les auteurs. Données publiques, justification de la
> construction et de la datation des chronologies sur
> patrimoines.midipyrenees.fr »

Ces données sont donc redistribuées ici, et **la citation est due** à tout
réutilisateur. Le détail chantier par chantier, avec les liens vers les
notices d'inventaire, est dans
**[referentiel/SOURCES.md](referentiel/SOURCES.md)**.

Les chantiers sont principalement des maisons et immeubles de Cahors, des
granges à charpente « cruck » du Quercy, et le château de Cabrerets.

### Où cette base est-elle utilisable ?

Les 27 sites se répartissent dans un rayon de **53 km autour de Cahors**
(44,5 N — 1,5 E), sur les communes de Cabrerets, Cahors, Capdenac-le-Haut,
Cours, Figeac, Floirac, Lacam-d'Ourcet, Salviac, Saint-Médard et Uzech.

Elle convient donc au **Lot et à ses voisins immédiats** : Quercy, Périgord,
Agenais, Rouergue occidental, Bas-Limousin — des pays qui partagent le même
climat océanique dégradé et ne sont séparés par aucune barrière.

Ordres de grandeur, à moduler selon le relief :

| distance au référentiel | ce qu'on peut en attendre |
|---|---|
| moins de 100 km, même climat | conditions idéales |
| 100 à 300 km, même zone climatique | utilisable, corrélations plus faibles |
| 300 à 600 km | à vérifier ; comparer plusieurs référentiels |
| au-delà, ou barrière climatique | ne pas dater dessus |

Pour situer votre chantier :

```bash
python analyse/B1_distances.py 44.84 0.92     # votre latitude, longitude
```

**Si votre bois vient d'ailleurs en France**, cette base ne conviendra
probablement pas. Cherchez une chronologie régionale — Inventaire général du
patrimoine de votre région, laboratoire CEDRE, ou l'ITRDB — et pointez
`DENDRO_CORPUS` dessus.

### Autres jeux inclus

- `referentiel_itrdb/` — chênes européens de l'*International Tree-Ring Data
  Bank* (**NOAA / NCEI, domaine public**), utiles pour comparer.
  <https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring>
- `referentiel_lot/lot46_QU.rwl` — le corpus du Lot réécrit au **format
  Tucson**, lisible par COFECHA, dplR ou TSAP. Mêmes auteurs, même citation.

---

## Installation

### Ce qu'il faut

- **Python 3.10 ou plus** — <https://www.python.org/downloads/>
  Sous Windows, cochez « Add Python to PATH » à l'installation.
- Environ **200 Mo** d'espace, plus la place pour vos photos.

### Les bibliothèques

```bash
pip install numpy scipy matplotlib pillow
```

Ces quatre-là suffisent pour la datation, et pour l'interface si vos photos
sont en JPEG. Deux ajouts selon vos besoins :

```bash
pip install rawpy          # lire les fichiers RAW (.ARW, .CR2, .NEF...)
pip install scikit-image   # recalage automatique des vues
```

`tkinter`, qui porte l'interface, est fourni avec Python sous Windows et
macOS. Sous Linux : `sudo apt install python3-tk`.

### Vérifier que tout fonctionne

```bash
python analyse/test_dendro.py
```

Vous devez lire `22 tests passes, 0 echecs`. Ces tests s'appuient sur un
corpus synthétique versionné : ils tournent même sans le référentiel réel.

L'un d'eux vérifie que la formule convertissant une position de calage en
année redonne exactement la date déclarée par chacune des 271 chronologies.
C'est ce qui garantit qu'un résultat n'est pas décalé d'un an.

### Si vous utilisez un autre référentiel

```bash
# Windows
set DENDRO_CORPUS=D:\mes-donnees\mon-corpus
# Linux, macOS
export DENDRO_CORPUS=/data/mon-corpus
```

---

## Utilisation

### Photographier la pièce

La qualité de la datation se joue ici, bien plus que dans le code.

1. **Poncer un rayon** de la moelle vers l'écorce, au grain fin. Sans ponçage,
   les cernes sont illisibles.
2. **Fixer l'appareil** sur pied, perpendiculaire à la coupe. Il ne doit plus
   bouger entre les prises.
3. **Une photo avec une règle** posée le long du rayon, pour l'échelle.
4. **Trois photos sans la règle**, avec des éclairages rasants de directions
   différentes. Un éclairage rasant révèle les cernes par leur relief ; en les
   combinant, on lit partout, y compris là où une lumière seule aveugle.
5. Ranger ces images dans un dossier.

![Les quatre prises de vue et leur fusion](livrables/prise_de_vue.jpg)

*Les quatre prises de vue, appareil immobile. La vue à la règle (1) ne sert
qu'à l'échelle et reste hors de la fusion : son réglet se plaquerait sur le
bois. Les trois éclairages rasants (2, 3, 4) éclairent chacun une partie du
rayon et en laissent une autre dans l'ombre ; leur fusion (5) donne l'image
de travail, lisible d'un bout à l'autre.*

> **Ces quatre images sont dans le dépôt**, en résolution réduite, sous
> [`exemples/sample03/`](exemples/). De quoi refaire tout le parcours sans
> avoir de bois sous la main.

### Lancer l'interface

```bash
python analyse/74_gui.py
```

Elle enchaîne quatre écrans.

**Écran 0 — le jeu d'images.** « Nouveau dossier d'images… », puis vous
désignez à la main, **vignettes à l'appui**, quelles vues entrent dans la
fusion et laquelle porte la règle. La vue à la règle doit être **exclue de la
fusion** : son réglet, très contrasté, viendrait se plaquer sur le bois. Elle
ne sert qu'à l'échelle. Le développement et le recalage prennent une à deux
minutes ; les jeux préparés sont mémorisés.

**Écran 1 — le rayon et l'échelle.** Deux clics : le centre de l'arbre, puis
le bout du rayon. « Calibrer l'échelle » bascule sur la vue à la règle ;
cliquez deux graduations et saisissez la distance réelle. L'appareil n'ayant
pas bougé, les coordonnées valent pour toutes les vues.

**Écran 2 — mesurer les cernes.** Le rayon est déroulé en une bande
horizontale, moelle à gauche, écorce à droite. Sous l'image, un profil de
contraste accompagne la lecture : chaque creux y correspond à une limite de
cerne.

> **Où cliquer ?** **À la fin de la zone claire**, là où commence la bande
> sombre et poreuse. Le chêne est à zones poreuses : chaque printemps il
> forme une rangée de gros vaisseaux, qui apparaît en sombre sur une surface
> poncée, tandis que le bois dense de fin d'été de l'année précédente
> apparaît clair. La limite entre deux années se trouve donc à la jonction
> des deux — au bord de la zone claire, juste avant que le bois ne
> s'assombrisse.
>
> Ce qui compte surtout est de **s'y tenir d'un cerne à l'autre** : une
> convention appliquée uniformément donne les mêmes largeurs, donc la même
> datation.

*Auto-détection.* Le bouton **AUTO-DÉTECTION** place une première série de
marqueurs, destinée à être corrigée. L'outil moyenne une bande de part et
d'autre de la ligne de référence pour en tirer un profil de luminosité,
retire les variations lentes puis normalise par le contraste local — ce qui
rend comparables une zone bien éclairée et une zone dans l'ombre. Il repère
ensuite les lignes les plus sombres, espacées d'au moins un demi-millimètre,
et remonte pour chacune jusqu'à la pente la plus raide qui y mène : le
marqueur est ainsi posé à la fin de la zone claire, selon la règle ci-dessus.
La détection s'arrête au bord du bois.

Elle se trompe régulièrement — cernes très serrés fondus en un seul, nœuds,
zones d'ombre. **C'est un point de départ, pas un résultat.** Reprenez tout à
la souris : glisser pour déplacer un marqueur, clic pour en ajouter un, clic
droit pour en supprimer. « Annuler » revient en arrière pas à pas.

Les marqueurs sont colorés pour guider la relecture : **rouge** pour un cerne
ordinaire, **jaune** tous les dix cernes pour se repérer dans le comptage,
**magenta** quand la largeur sort de l'intervalle 0,4 – 3,2 mm, ce qui
signale souvent un cerne oublié ou un marqueur en trop.

*Cernes douteux.* Un cerne dont vous n'êtes pas sûr — trop fin, interrompu,
peut-être un faux cerne — ne doit être ni supprimé ni accepté en silence :
**marquez-le comme douteux**. Sélectionnez-le d'un clic puis utilisez
**Marquer / démarquer** (ou double-cliquez dessus directement). Il s'affiche
alors en **orange tireté**, et **Douteux suivant** permet de circuler d'un
douteux à l'autre pour les revoir avant d'enregistrer.

Ce marquage n'est pas décoratif : à la datation, l'outil essaie **toutes les
combinaisons** de retrait des cernes douteux. Avec trois douteux, il teste
donc les huit séries possibles, et retient le calage qui ressort. C'est la
façon propre de traiter un doute — plutôt que de trancher soi-même au risque
de décaler toute la chronologie d'un an.

**Mesurez deux ou trois rayons** dans des directions différentes : c'est le
meilleur investissement possible, et le seul contrôle indépendant de votre
comptage.

**Écran 3 — dater.** Vous cochez les rayons à combiner ; l'outil affiche leur
accord deux à deux, le seuil de hasard correspondant, et vérifie que les
triangles de décalages se referment. Puis viennent les **années candidates**
(score, concordances, GLK, *t* maximal, avance sur l'hypothèse suivante), la
**liste nominative des chronologies concordantes** avec leur site et leur
période, la courbe superposée, et le **test de hasard**. Export CSV et PNG
dans `livrables/`.

Le **recouvrement minimal** exigé se règle en haut : 45 ans est la valeur de
travail. Une série courte oblige à descendre, ce qui augmente le risque de
fausse concordance. Une date qui change quand on bouge ce réglage n'est pas
une date — l'outil affiche le résultat pour plusieurs réglages.

### En ligne de commande

```python
import sys; sys.path.insert(0, "analyse")
from dendro import charger_corpus, dater, matchs

C = charger_corpus()
d = dater(C, largeurs_mm)                       # largeurs en mm, de la moelle
print(d["annee"], d["nb"], d["t_max"])
for m in matchs(C, largeurs_mm, d["annee"]):
    print(m["t"], m["serie"], m["debut"], m["fin"])
```

---

## Lire un résultat

Quatre questions, dans cet ordre.

1. **Combien de cernes ?** En dessous de 50, tenez le résultat pour une
   hypothèse, pas pour une date.
2. **Quelle avance sur la deuxième hypothèse ?** Si la meilleure année devance
   à peine la suivante, deux positions se valent et rien n'est tranché.
3. **Que dit le test de hasard ?** C'est la seule mesure honnête. Au-dessus de
   20 %, oubliez. En dessous de 5 %, le résultat devient défendable.
4. **Les rayons se recoupent-ils ?** Si les triangles de décalages ne se
   referment pas, reprenez le comptage avant tout.

Et souvenez-vous que la date porte sur le **dernier cerne mesuré** : il faut
encore ajouter les cernes non mesurés, puis l'aubier, pour parler d'abattage.

Formulez le résultat comme il est, pas comme vous l'espériez. « Dernier cerne
1439, abattage probable vers 1455, deux chances sur trois que ce soit juste »
est moins satisfaisant qu'une date sèche, et c'est la seule chose vraie.

---

## Organisation du dépôt

| | |
|---|---|
| `analyse/dendro.py` | le noyau : corpus, indices, balayage, datation, matchs |
| `analyse/74_gui.py` | l'interface de mesure et de datation |
| `analyse/test_dendro.py` | les tests |
| `analyse/corpus_test/` | corpus synthétique, pour tester sans référentiel |
| `referentiel/` | la base 46DENDRO, ses sources et les distances |
| `exemples/` | un jeu de photographies pour essayer l'outil |
| `livrables/` | mesures de cernes exportées, figures |

Les scripts numérotés (`00_` à `B1_`) sont l'historique de l'étude de cas :
chacun répond à une question précise et reste rejouable.

## Licence et citation

Le **code** est sous licence MIT, voir [LICENSE](LICENSE).

Le **référentiel 46DENDRO** n'est pas couvert par la licence MIT : ce sont des
données publiques dont les auteurs demandent à être cités. Si vous réutilisez
ce travail ou la base :

> Chronologies de chêne du Lot, Christophe Perrault et Olivier Girardclos,
> CEDRE Besançon / Inventaire général du patrimoine culturel, Région
> Midi-Pyrénées.

Les séries de l'**ITRDB** viennent de la NOAA / NCEI, domaine public.

## Pour aller plus loin

- **Inventaire général du patrimoine, Midi-Pyrénées** —
  <http://patrimoines.midipyrenees.fr/> : notices et rapports d'analyse des
  chantiers du référentiel.
- **ITRDB (NOAA)** —
  <https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring>
- **Format TRiDaS** — <https://www.tridas.org/>
