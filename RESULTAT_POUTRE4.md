# Poutre 4 — sample04, second corps de bâtiment

*Mesures du 23 août 2026 : trois rayons relevés à la main dans le GUI sur un
rayon poncé. Échelle 422,2 px/cm. Référentiel : 271 séries de chêne du Lot
(46DENDRO), 1013 – 1893.*

---

## Résultat

**Dernier cerne mesuré : 1439.** Série moyenne **1406 – 1439**.

Le rayon le plus extérieur (1455) atteint le bord du bois et va deux cernes
plus loin : **le dernier cerne conservé est vers 1441**.

**Abattage le plus probable : vers 1456**, fourchette 1445 – 1475.

Charpente du **troisième quart du XVe siècle** — ni le corps du XVIIe, ni celui
du XIIe/XIIIe. Une phase intermédiaire, ou une reprise de couverture sur un
bâti plus ancien.

---

## Les trois rayons se recoupent

C'est le contrôle décisif du comptage : trois lectures indépendantes du même
arbre doivent donner la même suite de bonnes et de mauvaises années.

| paire | corrélation | décalage | seuil de hasard (5 %) | |
|---|---|---|---|---|
| 1302 – 1455 | **0,505** | 6 cernes | 0,40 | significatif |
| 1302 – 1459 | **0,655** | 2 cernes | 0,37 | significatif |
| 1455 – 1459 | **0,519** | −4 cernes | 0,39 | significatif |

Les trois décalages sont **cohérents entre eux** : 6 − 2 = 4, et c'est
exactement le décalage mesuré indépendamment sur la troisième paire. Trois
mesures séparées qui se referment sans contradiction : le comptage tient.

Le décalage de 6 cernes du rayon 1455 s'explique : c'est le rayon qui va le
plus loin vers l'extérieur (bord du bois atteint, 1,3 mm restants) mais qui a
manqué les premiers cernes serrés près de la moelle — sa largeur moyenne,
4,25 mm, est la plus forte des trois.

| rayon | cernes | largeur moyenne | dernier cerne mesuré | bois restant |
|---|---|---|---|---|
| 1302 | 35 | 3,55 mm | 12,87 cm | 8,5 mm (~4 cernes) |
| 1455 | 31 | 4,25 mm | 13,70 cm | **1,3 mm (bord atteint)** |
| 1459 | 34 | 3,84 mm | 13,42 cm | 9,1 mm (~3,6 cernes) |

---

## La série moyenne date bien mieux qu'un rayon seul

Moyenner les trois rayons annule le bruit de lecture propre à chacun. L'effet
est massif :

| | un seul rayon (1302) | **moyenne des trois** |
|---|---|---|
| année trouvée | 1439 | **1439** |
| score de calage | 5,7 | **12,6** |
| séries du Lot concordantes (t ≥ 3,5) | 6 | **9** |
| Gleichläufigkeit | 66,4 % | **70,8 %** |
| t maximal | 4,58 | **7,07** |
| avance sur la 2e hypothèse | 1,6 | **7,3** |
| stabilité selon le réglage | 4/4 | **4/4** |
| **score atteint par pur hasard** | **38,6 %** | **4,8 %** |

Le point décisif est la dernière ligne. Sur 400 séries de substitution — même
spectre de croissance, mais tout calage vrai détruit — 38,6 % faisaient aussi
bien qu'un rayon isolé : le résultat ne valait rien à lui seul. Avec la
moyenne, elles ne sont plus que **4,8 %**.

Pris isolément, les rayons 1455 et 1459 donnent 1441 et 1482. Le premier est à
deux ans du résultat, le second est une fausse piste — que la moyenne écarte
avec une avance de 7,3 contre 1,9.

---

## Deux poutres, deux corps de bâtiment, la même année

La poutre 3 (sample03, autre corps, 74 cernes, mesurée le 22 août) donne elle
aussi **1439** pour son dernier cerne mesuré, dans le régime de réglages validé
(recouvrement minimal 45 à 55 ans).

Deux bois différents, deux corps différents, deux séances de mesure séparées :
même année. Cela va dans le sens d'une **campagne unique de charpente**, ou
d'un lot de bois commun.

---

## Ce qui pourrait encore être faux

**1439 est une année attractive.** Le référentiel du Lot y est le plus fourni
(90 séries couvrantes vers 1400 – 1440, contre 13 en médiane sur l'ensemble de
la période). Les séries de substitution tombent à ±2 ans de 1439 dans **4,2 %**
des cas, contre 0,6 % attendus d'un hasard uniforme. La convergence des deux
poutres reste donc à interpréter avec cette réserve.

**35 cernes, c'est court.** J'ai fait dater par la même méthode 60 morceaux de
35 cernes prélevés dans le référentiel lui-même, site d'origine exclu :
**52 % tombent juste** à ±1 an. À 74 cernes, 75 %. La longueur limite, pas la
qualité des mesures — d'où l'intérêt d'avoir moyenné trois rayons.

Estimation honnête : **deux chances sur trois** que 1439 soit la bonne année.
C'est nettement mieux qu'avec un seul rayon, et cela reste en deçà d'une
datation professionnelle publiée.

---

## À vérifier sur la pièce

Le rayon 1455 atteint le bord du bois. **Ce bord est-il de l'aubier ?** L'aubier
est plus clair et plus tendre que le duramen. Trois cas :

- **aubier complet, voire trace d'écorce** → l'abattage se fixe à quelques
  années près, vers 1445 – 1450 ;
- **aubier partiel** → fourchette actuelle, 1445 – 1475 ;
- **pas d'aubier** (bois équarri, aubier enlevé à la hache) → la date d'abattage
  peut être bien plus tardive, sans limite haute connue.

C'est la seule observation qui puisse encore resserrer nettement le résultat,
et elle se fait à l'œil sur la poutre.

---

## Méthode

Indices **diflog** (différence première des logarithmes de largeur), *t* de
Baillie-Pilcher, Gleichläufigkeit, comptage des séries concordantes plutôt
qu'un seul *t* maximal. Année du dernier cerne : `Y0 + o + L − 1`, formule
calée sur des morceaux de séries du Lot dont les dates sont connues.

Datation faite sur les séries **telles que mesurées**, sans retrait de cernes
douteux ni rognage : le premier passage annonçait 1440, mais cette valeur
venait de variantes rognées de la série et ne tenait pas.

## Fichiers

| | |
|---|---|
| mesures | `livrables/cernes_sample04_*.csv` |
| projets GUI | `travail4/jeux/sample04/projets/` (3 rayons) |
| scripts | `analyse/A3_poutre4_final.py`, `A4_stabilite.py`, `A5_coincidence.py`, `A6_poutre4_rayons.py` |
| figures | `diagnostic/poutre4_rayons.png`, `poutre4_final.png`, `poutre4_coincidence.png` |
| résultats | `travail4/poutre4_trois_rayons.json` |
