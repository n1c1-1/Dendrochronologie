# Étude de cas — quatre poutres d'une bâtisse du Périgord

Application de l'outil à un cas réel : une bâtisse de Dordogne (24480),
composée d'un corps du XVIIe siècle et d'un corps du XIIe/XIIIe. Quatre
poutres de chêne ont été photographiées et mesurées, deux ont pu être datées.

Ce document rend compte des échecs autant que des réussites : les deux
premières poutres n'ont donné aucune date, et les raisons de cet échec sont
instructives.

Pour la méthode elle-même, voir le [README](README.md).

---

## Le résultat

**Les poutres 3 et 4 donnent toutes deux 1439** comme année du dernier cerne
mesuré, alors qu'elles se trouvent dans deux corps de bâtiment différents et
qu'elles ont été mesurées séparément, à un jour d'intervalle.

**Abattage le plus probable : vers 1455**, fourchette 1445 – 1475. Une
charpente du troisième quart du XVe siècle, donc ni le corps du XVIIe, ni
celui du XIIe/XIIIe : une phase intermédiaire, ou une reprise de couverture
sur un bâti plus ancien.

Un abattage vers 1450 – 1460 en Dordogne place le chantier juste après la fin
de la guerre de Cent Ans dans la région — Castillon, 1453, est à 40 km. Les
reprises de charpente sont nombreuses en Périgord à cette période.

| | poutre 1 | poutre 2 | poutre 3 | poutre 4 |
|---|---|---|---|---|
| dossier | `sample/` | `sample02/` | `sample03/` | `sample04/` |
| cernes mesurés | — | ~40 | 74 | 35 / 31 / 34 |
| rayons | — | 1 | 2 | **3** |
| largeur moyenne | — | 3,8 – 5 mm | 1,24 mm | 3,55 mm |
| **dernier cerne** | indatable | indatable | **1439** | **1439** |

![Les deux poutres datées et leurs rayons](livrables/papier_fig1_poutres.jpg)

*Les deux poutres datées, avec les rayons mesurés. Cercle creux : la moelle.
Disque plein : l'extrémité du rayon mesuré.*

---

## Les deux échecs

### Poutre 1 — surface détruite

La coupe avait été faite à la tronçonneuse. Les stries de la chaîne imitent
des cernes réguliers et effacent les vrais : aucune périodicité radiale, aucune
continuité angulaire. Un détecteur de cernes par réseau de neurones
(DeepCS-TRD) a confirmé le diagnostic — il produit des réponses, mais sans
aucune organisation concentrique.

**Leçon** : il faut poncer. Aucun traitement d'image ne rattrape une surface
de tronçonneuse.

Détail dans [RESULTAT_DATATION.md](RESULTAT_DATATION.md).

### Poutre 2 — trop peu de cernes, poussés trop vite

Environ 40 à 45 cernes de 3,8 à 5 mm : un chêne jeune, poussé vite, sans doute
de haie. Deux raisons cumulées de ne pas pouvoir dater — la série est trop
courte, et un arbre à croissance rapide enregistre mal le climat régional.

C'est aussi sur cette poutre qu'une erreur de lecture a été commise puis
corrigée : les **rayons ligneux** du chêne, lignes claires perpendiculaires
aux cernes, avaient été comptés comme des cernes, ce qui doublait le compte.
Le propriétaire a tranché en marquant les vraies limites au crayon sur la
pièce.

Détail dans [RESULTAT_POUTRE2.md](RESULTAT_POUTRE2.md).

---

## Poutre 3 — 74 cernes, un rayon poncé

Deux rayons ont été mesurés sur une coupe poncée avec soin, la moelle repérée
à la graduation 16 d'une règle photographiée en place.

Le second rayon (74 cernes) donne **1439**, et il le donne dans tout le régime
de réglages validé — recouvrement minimal exigé de 45 à 55 ans :

| | |
|---|---|
| série | 1366 – 1439 |
| chronologies concordantes (*t* ≥ 3,5) | 2 |
| Gleichläufigkeit | 64,5 % |
| *t* maximal | 4,15 |

Le premier rayon, lui, ne donne aucun calage stable : il ne dépasse jamais
deux concordances. Un rayon isolé de 73 cernes ne suffisait donc pas.

---

## Poutre 4 — trois rayons, et le résultat bascule

C'est le cas le plus démonstratif du dépôt. Trois rayons ont été mesurés dans
des directions différentes, depuis le même centre.

### Les rayons se recoupent

| paire | corrélation | décalage | seuil de hasard (5 %) | |
|---|---|---|---|---|
| 1302 – 1455 | 0,505 | 6 cernes | 0,40 | significatif |
| 1302 – 1459 | 0,655 | 2 cernes | 0,37 | significatif |
| 1455 – 1459 | 0,519 | −4 cernes | 0,39 | significatif |

Les trois décalages **se referment** : 6 − 2 = 4, exactement la valeur mesurée
indépendamment sur la troisième paire. Trois lectures séparées sans
contradiction — le comptage tient.

Le décalage de 6 cernes du rayon 1455 s'explique : c'est celui qui va le plus
loin vers l'extérieur (bord du bois atteint, 1,3 mm restants) mais qui a
manqué les premiers cernes serrés près de la moelle. Sa largeur moyenne,
4,25 mm, est la plus forte des trois.

### La moyenne date, le rayon isolé non

| | un rayon (1302) | **moyenne des trois** |
|---|---|---|
| année | 1439 | **1439** |
| score de calage | 5,7 | **12,6** |
| chronologies concordantes | 6 | **9** |
| Gleichläufigkeit | 66,4 % | **70,8 %** |
| *t* maximal | 4,58 | **7,07** |
| avance sur la 2ᵉ hypothèse | 1,6 | **7,3** |
| **score atteint par pur hasard** | **38,6 %** | **4,8 %** |

La dernière ligne est la seule qui compte. Sur 400 séries de substitution,
38,6 % faisaient aussi bien qu'un rayon isolé : le résultat ne valait rien
seul. Avec la moyenne, elles ne sont plus que 4,8 %.

Pris isolément, les rayons 1455 et 1459 donnent 1441 et 1482. Le premier est à
deux ans du résultat, le second est une fausse piste que la moyenne écarte
avec une avance de 7,3 contre 1,9.

![Largeurs de cernes mesurées](livrables/papier_fig2_series.png)

*Largeurs de cernes depuis la moelle. En noir, la série moyenne après
alignement des rayons.*

### Les chronologies qui concordent

Les neuf séries du Lot qui s'accordent avec la moyenne des trois rayons au
calage 1439, classées par *t* :

| *t* | GLK | recouv. | chronologie | site |
|---|---|---|---|---|
| 7,07 | 62,1 % | 33 | CDOM.4 | Cahors, 63 rue Dominici |
| 5,84 | 81,8 % | 33 | C.AR.8 | Cahors, Archidiaconé |
| 4,87 | 73,3 % | 30 | C.AR.18 | Cahors, Archidiaconé |
| 4,28 | 78,8 % | 33 | C.AR.15 | Cahors, Archidiaconé |
| 3,93 | 69,7 % | 33 | Cabrerets.Chateau.13 | Cabrerets, château |

Ces sites sont à 60 km (Cahors) et 62 km (Cabrerets) de la bâtisse.

---

![Balayage et superposition](livrables/papier_fig3_datation.png)

*À gauche, le score de calage sur l'ensemble du référentiel : le maximum tombe
en 1439. À droite, la série de la poutre 4 superposée à la chronologie la plus
concordante.*

## Ce que valent ces dates

Trois réserves, données telles quelles.

**1. Les séries sont courtes.** La fiabilité de la méthode a été mesurée en
faisant redater des morceaux prélevés dans le référentiel lui-même, site
d'origine exclu : **52 % de datations justes à 35 cernes** (60 morceaux),
**75 % à 74 cernes** (40 morceaux). À 35 cernes, c'est à peine mieux que pile
ou face — d'où l'importance d'avoir moyenné trois rayons.

**2. 1439 est une année attractive.** Le référentiel du Lot est le plus
fourni vers 1400 – 1440 : jusqu'à **115 chronologies couvrantes**, contre 12
en médiane sur l'ensemble de la période. Les séries de substitution tombent à
±2 ans de 1439 dans **4,2 %** des cas, contre 0,6 % attendus d'un hasard
uniforme. La convergence des deux poutres doit être lue avec cette réserve.

**3. L'aubier n'est pas caractérisé.** Le rayon 1455 atteint le bord du bois,
mais rien ne dit si ce bord est de l'aubier. Trois cas :

- **aubier complet, voire trace d'écorce** → abattage vers 1445 – 1450 ;
- **aubier partiel** → fourchette actuelle, 1445 – 1475 ;
- **aubier enlevé à l'équarrissage** → terminus post quem seulement, sans
  limite haute.

C'est la seule observation qui puisse encore resserrer nettement le résultat,
et elle se fait à l'œil sur la pièce.

**Estimation honnête : deux chances sur trois que 1439 soit la bonne année.**
Nettement mieux que le hasard, en deçà d'une datation professionnelle publiée.

---

## Erreurs commises en chemin

Elles sont conservées ici parce qu'elles sont instructives.

- **Rayons ligneux comptés pour des cernes** sur la poutre 2, doublant le
  compte. Corrigé par un marquage manuel sur la pièce.
- **Formule d'année fausse d'un an** (`+L` au lieu de `+L−1`) dans les
  premiers scripts. Détectée en calant la formule sur des chronologies dont la
  date de fin est déclarée dans le fichier ; un test le vérifie désormais sur
  les 271 séries.
- **Datation sur variantes rognées** : un premier passage annonçait 1440, mais
  cette valeur venait de séries tronquées. La série telle que mesurée donne
  1439, pour tous les réglages.
- **Vue à la règle incluse dans la fusion** d'images, plaquant le réglet sur
  le bois. La règle ne sert qu'à l'échelle.
- **Fusion par choix de la meilleure vue**, qui recollait des éclairages
  incompatibles en damier. Remplacée par une fusion sans couture : éclairage
  de fond moyenné, détail pris à la vue localement la plus nette.

---

## Fichiers

| | |
|---|---|
| mesures | `livrables/cernes_*.csv` |
| projets de mesure | `travail4/*/projets/*.json` |
| résultats détaillés | [RESULTAT_DATATION.md](RESULTAT_DATATION.md), [RESULTAT_POUTRE2.md](RESULTAT_POUTRE2.md), [RESULTAT_POUTRE4.md](RESULTAT_POUTRE4.md) |
| scripts de l'étude | `analyse/A1_` à `analyse/A6_` |
| figures | `diagnostic/`, `livrables/` |

Référentiel : chronologies de chêne du Lot, Christophe Perrault et Olivier
Girardclos, CEDRE Besançon / Inventaire général du patrimoine culturel, Région
Midi-Pyrénées. Voir [referentiel/SOURCES.md](referentiel/SOURCES.md).
