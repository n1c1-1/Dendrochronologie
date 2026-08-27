# Résultat de la tentative de datation

**Date :** 21 août 2026 · **Photo analysée :** `sample/DSC03721.JPG` (la plus nette, 70 % de surface exploitable)
**Référentiel :** `46DENDRO` — 271 séries de chêne datées du Lot, 1013-1893, médiane 60 km de 24480

---

## 1. Verdict

> ## Aucune datation.
> Les six rayons mesurés donnent des scores **t compris entre 2,89 et 3,89**, tous **sous le niveau du hasard pur**, et proposent des années s'étalant de **1165 à 1746**. Il n'y a aucun signal.

Ce n'est pas une datation incertaine : c'est une **absence de résultat**. Conformément à la règle de décision calibrée (§4 du plan), je ne propose aucune année, même à titre d'hypothèse.

---

## 2. Les trois preuves que c'est bien une absence de signal

### Preuve 1 — Mes rayons ne se corrèlent pas entre eux

Six rayons du **même arbre**, sur la **même section**, doivent donner des séries quasi identiques. Corrélations obtenues :

| | R1 | R2 | R3 | R4 | R5 | R6 |
|---|---|---|---|---|---|---|
| **R1** | — | −0,12 | 0,36 | −0,05 | −0,01 | 0,14 |
| **R2** | −0,12 | — | 0,34 | 0,00 | −0,10 | −0,00 |
| **R3** | 0,36 | 0,34 | — | 0,20 | 0,22 | −0,07 |
| **R4** | −0,05 | 0,00 | 0,20 | — | −0,06 | −0,04 |
| **R5** | −0,01 | −0,10 | 0,22 | −0,06 | — | −0,06 |
| **R6** | 0,14 | −0,00 | −0,07 | −0,04 | −0,06 | — |

**Corrélation moyenne : 0,05.**
Attendu pour des rayons du même arbre bien mesurés : **0,60 à 0,85**. Attendu pour des séries sans aucun rapport : **0,00**.

Mes six mesures sont donc, statistiquement, **six bruits indépendants**. Elles ne mesurent pas la même séquence de cernes. Tout le reste en découle.

### Preuve 2 — Les scores sont dans la plage du hasard

J'ai daté 40 séries **purement aléatoires** contre le référentiel :

| | t maximal obtenu |
|---|---|
| Séries aléatoires — médiane | **3,51** |
| Séries aléatoires — 90ᵉ centile | **4,09** |
| Séries aléatoires — maximum | 4,58 |
| **Mes six mesures** | **2,89 à 3,89** |

Mes résultats sont **en dessous de la médiane du hasard**. Un bruit blanc ferait aussi bien.

### Preuve 3 — Le code de datation, lui, fonctionne

Contrôle sur des séries du corpus dont la date est connue, testées contre un référentiel excluant leur bâtiment d'origine :

| Condition | Datations correctes |
|---|---|
| Séries connues, mesure parfaite, 60 cernes | **33 %** ✔ conforme à la prévision de 31 % |
| + bruit de mesure 15 % | 9 % |
| + 1 cerne manqué | 0 % |
| **Ma mesure (désaccord de comptage 31 %)** | **0 %** |

**L'échec vient de la mesure sur photo, pas de la chaîne de datation.**

---

## 3. Ce qui est malgré tout établi

| Élément | Résultat | Fiabilité |
|---|---|---|
| Essence | **Chêne** (bandes poreuses en zone initiale, gros rayons ligneux) | élevée |
| Moelle | Localisée à (4567, 3874) px, affinée par maximisation de contraste (+19 %) | bonne |
| Nombre de cernes | **~60**, fourchette 48 à 66 selon le rayon | **faible** |
| Âge de l'arbre | ordre de 60 à 70 ans | indicative |
| Résolution disponible | ~48 px/mm, soit ~43 px par cerne | mesurée |
| Rayon de la section | 2 530 à 3 340 px selon la direction (croissance très excentrée) | bonne |

Le nombre de cernes reste une estimation : comme les rayons ne se corrèlent pas, je ne peux pas garantir le comptage.

---

## 4. Pourquoi la mesure a échoué — diagnostic

Quatre causes, par ordre d'importance :

1. **La surface brute de tronçonneuse.** Les stries de coupe créent un réseau de fausses bandes qui croisent les cernes. Sur les rubans radiaux, elles sont aussi contrastées que le signal recherché. C'est la cause principale : sans ponçage, il n'existe pas de critère robuste pour distinguer une limite de cerne d'une strie.
2. **La géométrie n'est pas récupérable.** J'ai essayé quatre approches — cercles concentriques, déroulé log-polaire avec recalage, modèle elliptique ajusté par contraste, centre par orientation locale des cernes. Aucune n'a amélioré le contraste de plus de 1 %. La coupe étant oblique à l'axe du tronc *et* la photo oblique à la coupe, les cernes ne sont ni des cercles ni des ellipses simples autour d'un centre unique.
3. **La profondeur de champ.** À f/5,6 sur un sujet oblique, une partie de chaque rayon est floue ; les cernes externes, les plus fins et les plus importants pour la date, sont les plus touchés.
4. **L'éclairage en soleil dur.** Le haut-gauche est surexposé (cernes lavés), le bas est dans l'ombre portée. La seule zone à la fois nette et bien exposée est trop restreinte pour répliquer la mesure.

---

## 5. Livrables

| Fichier | Contenu |
|---|---|
| [`livrables/cernes_annotes.jpg`](livrables/cernes_annotes.jpg) | Photo annotée : moelle, 6 rayons, un trait par cerne détecté, numérotation tous les 10 — **pour vérification manuelle** |
| [`livrables/cernes_annotes_pleine_resolution.jpg`](livrables/cernes_annotes_pleine_resolution.jpg) | Idem en 9504 × 6336 px, pour zoomer |
| [`livrables/verification_rubans.png`](livrables/verification_rubans.png) | Rubans radiaux déroulés avec les traits de détection — **c'est ici qu'on voit le mieux que les traits ne tombent pas toujours sur une bande sombre** |
| [`livrables/courbes_datation.png`](livrables/courbes_datation.png) | A : les 6 séries mesurées (elles ne se superposent pas) · B : scores de cross-dating contre le seuil de hasard · C : contrôle du code |
| [`livrables/series_mesurees.csv`](livrables/series_mesurees.csv) | Les mesures brutes (rayon, n° de cerne, position px, largeur px) |
| [`diagnostic/horizontalite.png`](diagnostic/horizontalite.png) | **La preuve visuelle** : en cyan les structures concentriques (candidats cernes), en orange les diagonales (stries de tronçonneuse). L'histogramme des pentes ne se sépare pas en deux populations |
| [`diagnostic/deux_photos.png`](diagnostic/deux_photos.png) | Le même rayon mesuré sur trois photos : les profils se superposent (r = 0,88) |
| [`diagnostic/regarder_50deg.png`](diagnostic/regarder_50deg.png) | Le bois à l'échelle 1:1, contraste égalisé — pour juger vous-même de la lisibilité |
| [`diagnostic/`](diagnostic/) | Toutes les étapes intermédiaires (déroulés polaires, redressements, masques, secteurs, chaînage) |
| [`analyse/`](analyse/) | Les 35 scripts, exécutables dans l'ordre |
| [`referentiel_lot/lot46_QU.rwl`](referentiel_lot/lot46_QU.rwl) | Le référentiel du Lot au format Tucson, prêt pour dplPy/CDendro |

**Comment vérifier vous-même :** ouvrez `verification_rubans.png`. Chaque trait rouge devrait tomber sur une bande sombre. Dans la moitié interne (rayon < 1200 px) c'est souvent le cas ; au-delà, les traits tombent fréquemment sur des stries de scie. C'est visible à l'œil nu et c'est l'origine de l'échec.

---

## 6. Ce qu'il faudrait pour aboutir

Par ordre d'efficacité, sachant que le référentiel, lui, est excellent et disponible :

1. **Poncer une seule bande radiale de 3 cm de large**, de la moelle à l'écorce (cale à main, grain 120 puis 240, 5 minutes) puis frotter de la craie blanche. C'est le geste qui supprime la cause n° 1. À lui seul il ferait probablement passer la corrélation inter-rayons de 0,05 à plus de 0,6.
2. **Rephotographier perpendiculairement**, à l'ombre ou au crépuscule, à f/11, avec un bracketing de mise au point de 5 à 7 vues (empilage ensuite). Supprime les causes 3 et 4.
3. Avec 1 + 2, la mesure redevient fiable et les chances de datation remontent à **26-35 %** (et 50-59 % si le bois est médiéval) — voir [`PLAN_DENDROCHRONOLOGIE.md`](PLAN_DENDROCHRONOLOGIE.md).
4. Si le bois n'est plus accessible : la dendrochronologie sur ces photos est **close**. Le recours serait le radiocarbone en *wiggle-matching* (±10-30 ans), qui ne dépend d'aucune mesure de cernes fine.

---

## 7bis. Seconde passe — huit approches supplémentaires

Sur demande, j'ai repris la mesure avec des méthodes plus élaborées. Résumé.

### Une faute de méthode corrigée d'abord
Ma corrélation inter-rayons de 0,05 était calculée **à décalage nul**. Si un rayon rate trois cernes internes, la corrélation s'effondre même quand le signal est bon. Recalculée **avec décalage libre** (±20 cernes), elle monte à **0,36** — mais deux séries purement aléatoires soumises à la même recherche de décalage donnent **0,40**. Mes rayons font donc toujours moins bien que le hasard, mais le chiffre honnête est 0,36, pas 0,05.

### Le résultat le plus important : mes détections sont RÉELLES
J'ai recalé DSC03720 et DSC03719 sur DSC03721 (points d'intérêt ORB + homographie, erreur médiane 3,3 px) et mesuré **le même rayon physique sur les trois photos** :

| Rayon | Accord entre photos | Cernes appariés à < 10 px |
|---|---|---|
| −65° | **0,90 à 0,95** | 69 à 86 % |
| −50° | **0,92 à 0,95** | 73 à 79 % |
| −80° | 0,54 à 0,85 | 45 à 84 % |
| −95° | 0,30 à 0,79 | 36 à 63 % |
| **Médiane** | **0,88** | — |

**Ce que je détecte existe physiquement sur le bois** et se reproduit sur trois clichés indépendants. Ce n'est pas du bruit d'image. C'est un changement important par rapport à ma première conclusion.

### Mais ce ne sont pas des cernes
Un cerne est une **courbe continue concentrique**. J'ai donc chaîné les détections d'un angle au suivant sur un secteur de 38°, avec tolérance aux interruptions :

| Structures continues sur… | Nombre |
|---|---|
| ≥ 30 % du secteur | 62 |
| ≥ 50 % du secteur | 55 |
| ≥ 70 % du secteur | 27 |
| **≥ 90 % du secteur** | **0** |

**Aucune structure ne traverse 90 % d'un arc de 38°.** Un cerne devrait les traverser tous.

En triant sur la pente (un cerne reste à rayon constant, une strie de tronçonneuse traverse en diagonale), il reste **26 structures réellement concentriques**, espacées de 81 px en médiane (1,7 mm) avec un coefficient de variation de **0,89** — un chêne réel est à 0,3-0,5. Et l'histogramme des pentes ne montre **aucune séparation bimodale** entre « cernes » et « stries » : c'est un continuum, donc il n'existe pas de population distincte de structures concentriques.

### Les autres tentatives
| Approche | Résultat |
|---|---|
| Cisaillement variable avec le rayon | corrélation 0,37 (inchangée) ; inclinaisons estimées aberrantes |
| Orientation à l'échelle des cernes | écart à la direction radiale : 78° aux échelles fines (= rayons ligneux, bien identifiés), **21,9°** à l'échelle des cernes — mieux, mais pas propre |
| Trajectoires suivant la normale aux cernes | dégénéré : les trajectoires fusionnent et partent en vrille (dérive jusqu'à 243°) |
| Détection par programmation dynamique | sur-régularise ou s'arrête trop tôt |
| Moyenne des profils sur 3 photos | gain réel sur le bruit, sans effet sur la corrélation inter-rayons |
| **Balayage de 48 jeux de paramètres** | corrélation inter-rayons entre **0,38 et 0,46** — jamais au-dessus du hasard (0,40) |

### Le test qui ferme définitivement la question : le spectre
Un signal de cernes est **quasi-périodique**. Son spectre doit montrer un pic net, à la **même période sur tous les rayons**. Mesuré :

| Rayon | Période dominante | Puissance au pic | Largeur du pic |
|---|---|---|---|
| A (−70°) | 81 px | 19 % | 47-191 px |
| B (−66°) | 68 px | 27 % | 68-113 px |
| C (−62°) | 93 px | 31 % | 90-93 px |
| D (−58°) | 57 px | 35 % | 56-153 px |
| E (−54°) | 93 px | 23 % | 49-191 px |
| F (−50°) | 64 px | 28 % | 56-180 px |
| G (−46°) | 93 px | 27 % | 44-133 px |
| H (−42°) | 113 px | 26 % | 78-170 px |
| **Bruit lissé de référence** | — | **30 % (médiane), 41 % (90ᵉ c.)** | — |

Deux constats sans appel :
1. **La période dominante varie de 57 à 113 px selon le rayon** — un facteur 2. Des cernes réels donneraient la même période partout, à ±20 % près.
2. **La puissance au pic (19-35 %) est celle d'un bruit lissé** (30 % en médiane). Aucun rayon ne dépasse le 90ᵉ centile du bruit.

Il n'y a donc **aucune périodicité de cerne** dans les profils radiaux. La démodulation de phase, appliquée ensuite, donne logiquement 15 à 28 « cernes » de 108 à 196 px de large — c'est-à-dire n'importe quoi.

**Les deux conditions nécessaires à une datation sont testées et toutes deux échouent** : pas de périodicité radiale (test spectral), pas de continuité angulaire (test de chaînage). Aucun algorithme, aussi sophistiqué soit-il, ne peut restituer une information absente de l'image.

---

## 7ter. Vérification par l'état de l'art : DeepCS-TRD

Dernière tentative, avec la méthode de référence actuelle plutôt que mes filtres faits main.

**DeepCS-TRD** (Marichal et al., *ICIAP 2025*, Springer) est le meilleur détecteur automatique de cernes sur sections entières : un U-Net qui remplace l'étape de détection de contours de CS-TRD. Il surpasse l'état de l'art sur les jeux UruDendro (mAP 0,829) et — point décisif pour nous — il est démontré sur des **images de scierie et de terrain prises au smartphone** (Douglas fir), donc sur surfaces brutes non poncées.

### Installation
Le code vise Shapely 1.7 et ne tourne pas tel quel sous Python 3.13. Correctifs apportés :
- **Shapely ≥ 2 interdit de sous-classer les géométries** (`LineString.__new__` renvoie toujours un `LineString`). Les classes `Curve`, `Ray` et `Ring` ont été réécrites en enveloppes à délégation.
- Les poids publiés sont des **resnet18**, pas le resnet34 par défaut.
- Garde-fou sur les courbes nulles, plus les dépendances manquantes.

**Validation de l'installation** : sur leur propre image de test (*Pinus taeda* poncé), la délinéation est quasi parfaite. La chaîne est donc saine.

### Résultat sur la poutre
Testé avec les trois jeux de poids, sur une version au domaine adapté (section détourée sur fond blanc, comme leurs images d'entraînement), seuils 0,20 puis 0,10 :

| Modèle | Cernes détectés |
|---|---|
| `256_gleditsia_1504` (feuillu à zone poreuse, le plus proche du chêne) | **0** |
| `0_all_1504` (toutes espèces) | **0** |
| `256_pinus_v1_1504` | **0** |

### Ce que le réseau a vu — [`livrables/etat_de_l_art_unet.png`](livrables/etat_de_l_art_unet.png)
La carte de probabilité brute est plus instructive que le compte final :

| | Pixels > 0,5 |
|---|---|
| Leur image de test, modèle gleditsia | 14,3 % |
| **Ma poutre, modèle gleditsia** | **15,2 %** |

**Le réseau répond autant sur mon bois que sur leur image de référence.** Mais l'organisation de cette réponse est radicalement différente : sur leur disque, de longs arcs concentriques continus ; sur ma poutre, **un tapis dense de fragments courts sans aucune organisation concentrique**.

Le U-Net détecte donc bien une texture sur mon bois — mais cette texture n'a pas la structure d'un cerne. C'est exactement ce que mes tests spectral et de chaînage indiquaient, cette fois confirmé par une méthode indépendante et publiée.

L'installation reste opérationnelle et s'appliquera immédiatement à de nouvelles photos ([`analyse/deepcstrd/`](analyse/deepcstrd/)).

### Diagnostic final
La surface porte une texture réelle et reproductible, mais **elle est dominée par les marques de coupe de la tronçonneuse**, et les cernes ne peuvent pas en être séparés. Je récupère 20 à 26 structures concentriques au lieu des ~60 cernes attendus. Or ma calibration exige au moins 50 cernes (et 50 ne donne que 13 % de réussite).

**La datation est donc hors d'atteinte sur ces photos, quelle que soit la méthode.** Ce n'est plus une limite de mon traitement : c'est l'information qui n'est pas dans l'image.

---

## 7. Une note de méthode

La calibration réalisée en amont (390 essais de validation croisée) avait établi qu'un résultat positif à t ≥ 5 avec marge ≥ 2 est fiable à ~100 %, et qu'en dessous de t = 4 il n'y a rien à interpréter. **Cette règle a joué son rôle** : elle m'a empêché de retenir le meilleur pic obtenu (t = 3,89, année 1165) qui aurait été une datation entièrement fausse, présentée avec l'apparence d'un résultat.

Un échec franc vaut mieux qu'une date inventée.
