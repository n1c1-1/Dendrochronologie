# Datation par dendrochronologie de poutres anciennes

Datation de quatre poutres de chêne d'une bâtisse de Dordogne (24480), à
partir de photographies et du référentiel de chêne du Lot. Tout est fait en
Python : développement des images, mesure des cernes dans une interface
dédiée, puis calage sur le référentiel.

La bâtisse comporte un corps du XVIIe siècle et un corps du XIIe/XIIIe.

> **Vous découvrez la dendrochronologie, ou vous voulez dater vos propres
> bois ?** Commencez par le **[GUIDE.md](GUIDE.md)** : ce qu'est la méthode,
> comment elle fonctionne, ses limites, la portée géographique des
> référentiels fournis, puis l'installation et l'usage détaillé de l'outil.

---

## Résultats

| poutre | cernes mesurés | résultat | confiance |
|---|---|---|---|
| 1 (`sample`) | — | **indatable** : surface détruite à la tronçonneuse, aucun signal de cerne exploitable | — |
| 2 (`sample02`) | ~40–45 | **indatable** : trop peu de cernes, chêne poussé vite (3,8–5 mm) | — |
| 3 (`sample03`) | 74, deux rayons | dernier cerne **1439**, série 1367–1439 | 2 séries concordantes, GLK 68 %, *t* 4,46 |
| 4 (`sample04`) | 35, trois rayons | dernier cerne **1439**, série 1406–1439 | 9 séries concordantes, GLK 70,8 %, *t* 7,07 |

**Deux poutres de deux corps de bâtiment différents, mesurées séparément,
tombent sur la même année.** Abattage estimé vers 1455 (fourchette
1445–1475) une fois l'aubier pris en compte — troisième quart du XVe siècle,
juste après la fin de la guerre de Cent Ans dans la région.

Le détail, y compris ce qui pourrait être faux, est dans
[RESULTAT_POUTRE4.md](RESULTAT_POUTRE4.md),
[RESULTAT_DATATION.md](RESULTAT_DATATION.md) et
[RESULTAT_POUTRE2.md](RESULTAT_POUTRE2.md).

### Ce que valent ces dates

Elles sont données avec leur incertitude, mesurée et non estimée à vue :

- **Fiabilité de la méthode à 35 cernes : 52 %.** Mesurée en faisant dater
  60 morceaux de 35 cernes prélevés dans le référentiel lui-même, site
  d'origine exclu. À 74 cernes : 75 %.
- **Test de hasard.** 200 à 500 séries de substitution — même spectre de
  croissance, calage détruit — sont datées par la même méthode. Pour la série
  moyenne de la poutre 4, seules 5 % atteignent un aussi bon score.
- **1439 est une année attractive** : le référentiel du Lot y est le plus
  fourni (90 séries couvrantes contre 13 en médiane), et le hasard y tombe
  4 % du temps au lieu de 0,6 %.

Conclusion honnête : deux chances sur trois que 1439 soit juste. C'est bien
au-dessus du hasard, et en deçà d'une datation professionnelle publiée.

---

## Le référentiel est inclus

Les datations s'appuient sur **46DENDRO** : 271 séries de chêne du Lot,
1013–1893, mesurées par **Christophe Perrault** et **Olivier Girardclos**
(laboratoire CEDRE, Besançon) pour l'**Inventaire général du patrimoine
culturel de la Région Midi-Pyrénées**.

Ces données sont publiques et leurs métadonnées TRiDaS demandent la citation
des auteurs. Elles sont donc redistribuées ici, dans `referentiel/46DENDRO/`,
avec le détail des 27 chantiers, leurs auteurs et leurs notices d'inventaire
dans **[referentiel/SOURCES.md](referentiel/SOURCES.md)**.

> Merci de citer les auteurs. Données publiques, justification de la
> construction et de la datation des chronologies sur
> patrimoines.midipyrenees.fr

Le corpus est cherché dans `referentiel/46DENDRO/`, ou à l'emplacement
indiqué par la variable d'environnement `DENDRO_CORPUS`. Un **corpus
synthétique** est également versionné dans `analyse/corpus_test/` : il permet
de lancer les tests sans le vrai référentiel, mais évidemment pas de dater
une vraie poutre.

---

## Prise en main

```bash
pip install numpy scipy matplotlib pillow rawpy scikit-image

python analyse/test_dendro.py      # vérifie la chaîne (22 tests)
python analyse/74_gui.py           # l'interface de mesure et de datation
```

L'interface enchaîne quatre écrans :

0. **Jeux d'images** — préparer un dossier de photos, ou reprendre un travail.
   Vous désignez à la main les vues à fusionner et celle qui porte la règle.
1. **Vue d'ensemble** — deux clics pour le centre de l'arbre et le bout du
   rayon ; calibration de l'échelle sur la vue à la règle.
2. **Le rayon déroulé** — pré-détection des cernes, puis correction à la
   souris. Les cernes douteux se marquent, la datation en tient compte.
3. **Datation** — combinaison des rayons, années candidates, **liste
   nominative des séries du référentiel qui concordent**, courbe superposée,
   test de hasard en tâche de fond, export CSV et PNG.

---

## Méthode

- **Indices `diflog`** : différence première du logarithme des largeurs.
  Comparée à quatre autres indexations (Baillie-Pilcher, spline, ratio) par
  validation croisée sur le référentiel ; c'est elle qui gagne.
- **Statistiques** : *t* de Baillie-Pilcher et Gleichläufigkeit, avec un
  recouvrement minimal exigé.
- **On compte les concordances** plutôt que de retenir le *t* le plus élevé :
  un *t* fort isolé se produit très souvent par hasard sur une série courte.
- **Plusieurs rayons.** Leur accord est le contrôle du comptage : les
  décalages entre paires doivent se refermer (si A→B vaut 6 et A→C vaut 2,
  alors B→C doit valoir −4). La série moyenne date bien mieux qu'un rayon
  isolé — pour la poutre 4, *t* passe de 4,58 à 7,07 et la part du hasard
  de 38,6 % à 5 %.
- **Année du dernier cerne : `Y0 + o + L − 1`** (L = nombre de largeurs).
  Vérifiée contre le champ `TER` des 271 séries du référentiel : exacte pour
  les 271.

### Traitement des images

Photos RAW, appareil immobile, plusieurs éclairages. La fusion prend
**l'éclairage de fond dans la moyenne des vues** et le **détail dans la vue
localement la plus nette**, avec des poids progressifs. Un simple choix de la
meilleure vue par zone recolle des éclairages incompatibles et produit une
image en damier. La vue portant la règle sert uniquement à l'échelle : son
réglet, très contrasté, viendrait se plaquer sur le bois.

---

## Organisation

| | |
|---|---|
| `analyse/dendro.py` | le noyau : corpus, indices, balayage, datation, matchs |
| `analyse/test_dendro.py` | 22 tests, dont la vérification de la formule d'année |
| `analyse/74_gui.py` | l'interface de mesure et de datation |
| `analyse/A3` à `A6` | analyses finales de la poutre 4 |
| `analyse/corpus_test/` | corpus synthétique pour les tests |
| `livrables/cernes_*.csv` | **les mesures de cernes** — la donnée irremplaçable |
| `travail4/*/projets/*.json` | les rayons mesurés dans l'interface |
| `RESULTAT_*.md` | les rapports, avec leurs réserves |

Les scripts numérotés `00` à `95` retracent la progression, y compris les
impasses (détection automatique de cernes, redressement log-polaire, U-Net).
Ceux marqués `[PERIME]` en tête ont été remplacés ; ils restent pour la trace
du raisonnement.

Les photos brutes (plusieurs Go) et les tableaux intermédiaires `.npy` ne
sont pas versionnés.

---

## Licence et citation

Le **code** est sous licence MIT, voir [LICENSE](LICENSE).

Les **mesures de cernes** (`livrables/cernes_*.csv` et les projets de
`travail4/*/projets/`) sont un relevé original : réutilisables avec citation.

Le **référentiel 46DENDRO** n'est pas couvert par la licence MIT. Ce sont des
données publiques dont les auteurs demandent à être cités. Si vous réutilisez
les datations ou le référentiel :

> Datation dendrochronologique de quatre poutres (Dordogne, 24480), 2026.
> Référentiel : chronologies de chêne du Lot, Christophe Perrault et Olivier
> Girardclos, CEDRE Besançon / Inventaire général du patrimoine culturel,
> Région Midi-Pyrénées.

Les séries de l'**ITRDB** (`referentiel_itrdb/`), utilisées seulement en
comparaison, viennent de la NOAA / NCEI et sont dans le domaine public.

Le détail chantier par chantier est dans
[referentiel/SOURCES.md](referentiel/SOURCES.md), régénérable par
`python analyse/B0_sources.py`.
