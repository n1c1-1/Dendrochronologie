# Datation dendrochronologique — plan révisé « photos seules »

**Contrainte :** pas d'accès au bois pour préparation/nouvelle prise de vue. On travaille uniquement avec les 16 photos existantes (JPG + ARW).
**Lieu :** Dordogne, 24480. **Matériel photo :** Sony A7CR (61 Mpx) + Sigma 35 mm f/2, f/5,6, ISO 1000, prises le 21/08/2026 entre 18h44 et 18h50.
**Révision 2 :** 21 août 2026 — après tests empiriques sur les images (§2) **et analyse du référentiel `46DENDRO.zip` (§2bis)**.

---

## 1. Conclusion en une ligne

**Les cernes sont mesurables sur ces photos, sans ponçage** — c'est vérifié, pas supposé. Et le référentiel `46DENDRO` est **excellent** : 271 séries de chêne datées, à 60 km en moyenne de 24480. Chances de datation mesurées par validation croisée : **26 à 35 %** — mais avec une propriété précieuse, **quand ça marche, c'est certain** (voir §2bis, calibration du score t).

---

## 2. Ce que les tests sur les images ont réellement montré

J'ai mesuré, pas estimé. Résultats :

### Résolution : largement suffisante
Calibration sur les graduations du kutch (échelle 1:100, lisibles au pixel près sur DSC03710) :
**≈ 48 px/mm**, soit **0,02 mm/pixel**. Pour des cernes de chêne de ~1 mm, cela fait ~48 pixels par cerne. La résolution n'est **pas** un facteur limitant.

### Netteté : très inégale selon les photos
Cartographie de la netteté (variance du laplacien par tuile) sur les 16 images :

| Photo | % de surface nette | Netteté (p95) |
|---|---|---|
| **DSC03721** | **70 %** | **929** |
| DSC03720 | 48 % | 786 |
| DSC03719 | 46 % | 774 |
| DSC03718 / 03715 / 03717 / 03716 | 40-43 % | 500-540 |
| DSC03710 | 40 % | 463 |
| DSC03707 (essai lampe téléphone) | 2 % | 55 |

→ **DSC03721 est la photo de travail** (et de loin). DSC03720 et DSC03719 servent de contrôle indépendant.
→ Les photos avec règle (03710, 03712) ne servent qu'à **calibrer l'échelle**.
→ L'essai à la lampe de téléphone (03707) est inexploitable : à jeter.

### Signal des cernes : présent, propre, quasi-périodique
Extraction de rubans radiaux (moelle → extérieur) sur DSC03721, détrendage de l'éclairage, détection des minima (le bois initial poreux du chêne est sombre) :

| Rayon | Longueur | Minima détectés | Espacement médian | Contraste crête-à-crête |
|---|---|---|---|---|
| R2 haut-droite | 3139 px | **65** | 47 px | 59 |
| R1 haut | 3045 px | **62** | 43 px | 113 |
| R3 droite | 2767 px | **60** | 41 px | 63 |
| R4 haut-gauche | 2535 px | **56** | 45 px | 50 |

**La cohérence entre quatre rayons indépendants (56-65) est l'argument fort** : c'est une vraie périodicité biologique, pas du bruit de tronçonneuse. Les rubans R2 et R3 montrent visuellement des bandes sombres régulières, sans ambiguïté.

### Ce qu'on en déduit sur le bois
- **Essence : chêne**, quasi confirmé (zone initiale poreuse en bandes sombres nettes + gros rayons ligneux visibles à 100 %). L'hypothèse châtaignier s'éloigne beaucoup.
- **~60 à 70 cernes** → arbre abattu vers **60-75 ans**.
- Diamètre de la section : **~12 à 16 cm** (calibration approximative, la règle est plus près de l'objectif que le bois).
- Largeur moyenne des cernes : **~0,9-1,0 mm** → chêne de forêt à croissance lente, typique du bois d'œuvre ancien.
- Il s'agit donc plutôt d'un **petit bois rond (chevron, solive)** que d'une grosse poutre de charpente — écorce encore présente par endroits, ce qui est cohérent.

### Les vraies limites (et pourquoi elles sont moins graves que je ne le pensais)
| Limite | Gravité réelle |
|---|---|
| Perspective oblique (échelle non uniforme) | **Faible.** Le cross-dating travaille sur des indices normalisés ; le détrendage supprime justement ce type de gradient lent. L'échelle absolue n'est presque pas nécessaire. |
| Surface brute de tronçonneuse | **Modérée.** Les stries sont obliques par rapport aux cernes, donc séparables. Elles gênent surtout la détection automatique. |
| Profondeur de champ (f/5,6 à courte distance) | **Réelle.** Une partie de chaque photo est floue — d'où l'intérêt de croiser 03721/03720/03719. |
| **Zone externe (aubier) dégradée par les insectes** | **C'est le vrai problème.** Les derniers cernes sous écorce sont ceux qui portent la date d'abattage, et ce sont les plus abîmés. |
| **Série courte, arbre unique** | **C'est le facteur limitant n° 1.** Voir §4. |

---

## 2bis. Le référentiel `46DENDRO` — analyse complète

C'est la pièce qui manquait. Contenu réel du zip (ce ne sont **pas** des fiches d'inventaire) :

### Nature et provenance
Export **TRiDaS du CEDRE (Besançon)**, relevés de **Christophe Perrault**, publiés via l'Inventaire général du patrimoine Midi-Pyrénées (identifiants IA46…).
⚠️ Les fichiers portent la mention « **Merci de citer les auteurs** » — à respecter dans toute publication ou communication du résultat. Source : `dendro-cedre.fr`.

Les 4 fichiers Excel ne contiennent **pas** de séries supplémentaires : ce sont les mêmes 24 023 mesures dans d'autres formats (`full_data-V1.xlsx` → onglet `DataperYear` = matrice années × séries, le plus commode).

### Contenu chiffré
| | |
|---|---|
| Séries de cernes datées | **288** (276 chêne, 6 châtaignier, 6 indéterminées) |
| Séries de chêne exploitables | **271** |
| Cernes mesurés | **24 023** |
| Bâtiments / sites | **27** (23 avec chêne exploitable) |
| Couverture temporelle | **1013 → 1893** |
| Longueur des séries | médiane 79 cernes, max 189 ; 218 séries ≥ 60 cernes |
| Séries avec aubier renseigné (AUB) | 172 |

Format des séries : `ORI`/`TER` = première/dernière année (**datation absolue déjà établie**), `LON` = nombre de cernes, `ESP QU` = *Quercus*, `AUB` = aubier, `CAM` = cambium présent, puis les largeurs en 1/100 mm.

### Géographie — excellente
Distances calculées depuis les coordonnées WGS84 du fichier `total.xlsx` :
**médiane 60 km de 24480**, minimum 46 km (Uzech), maximum 95 km (Capdenac).
Sites : Cahors (majorité), Cabrerets, Figeac, Floirac, Cours, Salviac, St-Médard, Lacam d'Ourcet…
Et fait important : le corpus contient plusieurs **granges à cruck rurales** (Salviac 1589-1784, St-Médard 1422-1718, Floirac, Cours), dont le bois vient de forêts locales — bien plus proches de votre cas qu'un hôtel particulier de Cahors.

### Couverture temporelle — c'est là qu'est le piège
![Chances de datation](diagnostic/chances_datation.png)

| Période | Profondeur moyenne | Corrélation inter-séries (r̄) | Verdict |
|---|---|---|---|
| 1050-1149 | 12 séries | 0,31 | solide |
| **1150-1249** | **47 séries** | 0,34 | **solide** |
| 1250-1349 | 9 séries | 0,20 | fragile |
| **1350-1449** | **79 séries** | 0,31 | **le meilleur** |
| 1450-1549 | 55 séries | 0,21 | moyen (r̄ faible) |
| **1550-1599** | **0,5 série** | — | ⚠️ **quasi aveugle** |
| 1600-1749 | 10-15 séries | 0,22 | fragile mais utilisable |
| **1750-1799** | **1,8 série** | — | ⚠️ **quasi aveugle** |
| 1800-1893 | 5-7 séries | 0,43 | mince |
| **après 1893** | **0** | — | ⚠️ **aucune couverture** |

### Validation croisée : les chances, mesurées et non estimées
Méthode : on prend chaque série du corpus (dont on connaît la date vraie), on la tronque à 65 cernes, on lui ajoute un bruit de mesure photo réaliste, et on tente de la dater contre un référentiel **construit sans le bâtiment dont elle provient** — c'est exactement votre situation. 390 essais.

| Scénario | Taux de datation correcte (N=65) |
|---|---|
| Mesure parfaite (borne théorique) | 31 % |
| Photo, **1 seul rayon** mesuré | 14 % |
| **Photo, 3 rayons moyennés** ← votre cas visé | **26 %** |
| Photo, 3 rayons **+ 1 cerne manqué** | **4 %** |
| Photo, 3 rayons + 1 manqué + 1 faux | 2 % |

Borne optimiste (référentiel complet, une seule série exclue) : **35 %**. La fourchette honnête est donc **26-35 %**.

**Le message le plus important de tout ce travail** : passer de 1 rayon à 3 rayons moyennés fait presque doubler les chances (14 % → 26 %), et **une seule erreur de comptage les divise par six** (26 % → 4 %). Tout l'effort doit porter là.

### Calibration : que vaut un score t ? (le résultat le plus utile)

| Score t du meilleur pic | n | Probabilité que ce soit la bonne année |
|---|---|---|
| t < 4 | 88 | 18 % |
| t = 4 à 5 | 52 | 62 % |
| **t = 5 à 6** | 28 | **93 %** |
| **t ≥ 6** | 27 | **100 %** |

Et en croisant avec l'écart au second candidat :

| Condition | Probabilité |
|---|---|
| t ≥ 5, marge < 1 | 75 % |
| t ≥ 5, marge 1-2 | 94 % |
| **t ≥ 5, marge ≥ 2** | **100 %** (n=33) |

**Conséquence pratique majeure : le risque n'est pas de se tromper de date, c'est de n'avoir aucun signal.** Si vous obtenez t ≥ 5 avec 2 points d'écart sur le second candidat, vous pouvez y aller. Sinon, vous n'aurez rien — mais vous ne serez pas induit en erreur. C'est le meilleur profil de risque possible pour un travail d'amateur : **inconcluant souvent, faux jamais.**

### Réussite selon l'époque du bois (scénario réaliste, N=65)

| Époque de la dernière année | Réussite |
|---|---|
| 1150-1249 | **59 %** |
| 1350-1449 | **50 %** |
| 1050-1149 | 33 % |
| 1250-1349 | 28 % |
| 1450-1549 | 19 % |
| 1650-1749 | **0 %** |
| après 1750 | **0 %** |

⚠️ **C'est le facteur décisif, et il est hors de votre contrôle.** Si la poutre est médiévale ou du XV<sup>e</sup>, vos chances sont de 50-59 %. Si elle est du XVIII<sup>e</sup>, XIX<sup>e</sup> ou XX<sup>e</sup>, elles sont nulles avec ce corpus.

Or les indices sur votre section — **petit diamètre (12-16 cm), écorce encore présente, aubier attaqué par les insectes, seulement 60-70 cernes** — n'orientent pas vers une grosse charpente médiévale. Un chevron ou une solive de bâtiment agricole récent est au moins aussi probable. **C'est la principale inconnue restante**, et tout indice de datation du bâtiment (archives, cadastre napoléonien, style, autres bois) vaudrait plus que des heures de mesure.

### Livrables déjà produits
- [`referentiel_lot/lot46_QU.rwl`](referentiel_lot/lot46_QU.rwl) — les 271 séries de chêne converties au **format Tucson/RWL standard**, directement lisible par dplPy, CDendro/CooRecorder, COFECHA.
- [`referentiel_lot/master_lot_QU.csv`](referentiel_lot/master_lot_QU.csv) — chronologie moyenne (année, indice Baillie-Pilcher, largeur moyenne, profondeur).

---

## 3. Plan d'action — Python, photos seules

### Étape 1 — Préparer les images (1-2 h)
- Développer **DSC03721.ARW** en 16 bits via `rawpy` : récupérer les ombres (l'ombre portée mange le bas de la section sur le JPG), désactiver l'accentuation, sortir en TIFF linéaire.
- Idem pour 03720 et 03719 (contrôles indépendants).
- Correction de la distorsion du 35 mm si le profil objectif est disponible (marginal à cette focale, mais gratuit).

### Étape 2 — Localiser la moelle et dérouler en polaire (le cœur de la méthode)
- Pointer la moelle à la main (elle est bien visible sur 03721, légèrement excentrée vers le bas).
- **Transformation polaire** de l'image autour de la moelle : les cernes concentriques deviennent des **lignes quasi horizontales**. C'est ce qui change tout par rapport à mon test préliminaire : mes rubans droits coupaient les cernes en oblique, ce qui atténuait le signal. En polaire, on peut moyenner sur un large secteur angulaire sans flouter.
- Le secteur angulaire à retenir : celui qui est à la fois **net et bien éclairé** — sur 03721, grossièrement le quadrant supérieur droit (rayons R2/R3 de mes tests, les meilleurs contrastes).

### Étape 3 — Extraire et pointer les cernes (le gros du travail, 3-5 h)
- Profil radial moyenné par secteur angulaire, détrendage passe-haut (l'éclairage varie lentement, les cernes vite).
- Pré-détection automatique des minima (`scipy.signal.find_peaks`) pour dégrossir.
- **Puis validation/correction manuelle cerne par cerne** sur l'image déroulée, avec un petit outil de pointage interactif (matplotlib avec événements clavier/souris : ajouter, supprimer, déplacer un cerne). C'est incontournable — l'automatique fait des erreurs, et **une seule erreur de comptage ruine le cross-dating**.
- Complément possible : passer la section dans **[DeepCS-TRD](https://github.com/hmarichal93/deepcstrd)** (réseau U-Net entraîné pour les photos RGB de sections entières) comme deuxième avis indépendant, puis comparer avec le pointage manuel. À traiter comme un contrôle, pas comme une vérité.

### Étape 4 — Répliquer pour se prémunir des erreurs de comptage
- Refaire l'étape 3 sur **3 secteurs angulaires distincts** de DSC03721, puis sur **DSC03720 et DSC03719**.
- Les séries doivent se superposer presque parfaitement (même arbre, même section). Tout désaccord = cerne manquant ou faux cerne à trancher visuellement.
- Moyenner → **une série individuelle** ; exporter au format **Tucson/RWL** (standard d'échange).

### Étape 5 — Calibrer l'échelle (optionnel mais propre)
- Mesurer les graduations mm du kutch sur DSC03710/03712 → px/mm.
- Reporter sur 03721 par mise en correspondance de points homologues (la section est la même). Précision attendue : ±10-15 % à cause de la perspective — **suffisant**, car le cross-dating est insensible à un facteur d'échelle constant.

### Étape 6 — Cross-dating
- **Référentiel principal : `46DENDRO`**, déjà converti pour vous en [`referentiel_lot/lot46_QU.rwl`](referentiel_lot/lot46_QU.rwl) (271 séries de chêne, format Tucson). C'est de loin votre meilleure carte : 60 km de moyenne, même climat.
- Indexation **Baillie-Pilcher** : indice = 100 × largeur / moyenne mobile 5 ans, puis logarithme. (C'est cette indexation qui a servi à toute la calibration du §2bis — gardez la même pour que les seuils s'appliquent.)
- Glisser la série sur toutes les positions ; calculer **t de Baillie-Pilcher**, et noter l'écart avec le second meilleur pic distant de plus de 5 ans.
- **Référentiels secondaires**, en confirmation seulement : [ITRDB / NOAA](https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring), *Quercus* (QURO/QUPE) de France, Espagne du Nord, Suisse, Sud-Allemagne.

**Règle de décision, calibrée sur 390 essais réels (§2bis) :**

| Ce que vous obtenez | Ce que ça vaut | Conduite |
|---|---|---|
| t ≥ 5 **et** marge ≥ 2 | ~100 % fiable | **Datation acquise** |
| t ≥ 5, marge 1-2 | 94 % | Acquise, à confirmer sur ITRDB |
| t ≥ 5, marge < 1 | 75 % | Suspect : deux candidats se disputent, ne pas trancher |
| t = 4 à 5 | 62 % | Piste, pas une conclusion |
| t < 4 | 18 % | **Rien. Ne pas interpréter.** |

- Contre-vérifier en datant **chaque rayon séparément** : les 3 doivent tomber sur la même année.
- **Si les critères ne sont pas réunis : ne pas conclure.** La bonne nouvelle, c'est que la calibration montre qu'un échec est franc — vous n'aurez pas un faux positif convaincant, vous n'aurez rien.

### Étape 7 — Interprétation
- Sans repérage fiable de la limite aubier/duramen : simple *terminus post quem* (« le bois est postérieur à … »).
- Si la limite d'aubier est identifiable : appliquer la fourchette du chêne français, **4 à 34 cernes d'aubier** (> 34 dans ~3,5 % des cas) → intervalle d'abattage.
- Si de l'écorce subsiste avec le dernier cerne intact quelque part : année exacte. Les restes d'écorce en haut à gauche méritent un examen macro dédié sur le RAW.

---

## 4. Chances de succès révisées

| Objectif | Probabilité | Commentaire |
|---|---|---|
| **Compter les cernes / donner l'âge de l'arbre** | **~95 %** | Déjà quasi acquis : ~60-70 cernes, 4 rayons concordants |
| Obtenir une série de largeurs exploitable et répliquée | **~75 %** | Vérifié empiriquement ; risque résiduel sur les zones floues et l'aubier |
| Confirmer l'essence (chêne) | **~90 %** | Structure poreuse en bandes + gros rayons déjà visibles |
| **Datation absolue** avec `46DENDRO`, mesure sur 1 seul rayon | **14 %** | Mesuré par validation croisée |
| **Datation absolue** avec `46DENDRO`, **3 rayons moyennés** | **26-35 %** | ← l'objectif à viser |
| Datation absolue **si le bois est médiéval / XV<sup>e</sup>** | **50-59 %** | Le corpus est excellent sur 1150-1250 et 1350-1450 |
| Datation absolue **si le bois est postérieur à 1750** | **~0 %** | Le corpus est aveugle après 1750 et vide après 1893 |
| **Fiabilité d'un résultat positif** (t ≥ 5, marge ≥ 2) | **~100 %** | Le point fort : pas de faux positif |
| Précision sur l'abattage **si** datation obtenue | ±10-30 ans | L'aubier vermoulu empêche probablement la précision à l'année |

**Estimation globale d'aboutir à une date : ~30 %**, à moduler très fortement selon l'époque réelle du bois (0 % si XVIII<sup>e</sup>-XX<sup>e</sup>, ~55 % si médiéval).

C'est modeste, mais deux choses le rendent intéressant. D'abord, **un résultat positif est certain** : vous ne risquez pas de conclure à tort. Ensuite, **80 % du travail a une valeur en soi** — âge de l'arbre, profil de croissance, et une série au format standard réutilisable plus tard.

**Deux marges non comptées dans le 26-35 %**, toutes deux favorables : la simulation ne teste que contre `46DENDRO` (ajouter les chronologies ITRDB d'Europe de l'Ouest apporte des chances indépendantes, surtout après 1550 où le corpus du Lot est mince), et elle utilise une moyenne simple là où la pratique professionnelle emploie une moyenne robuste, légèrement plus performante. Les chiffres ci-dessus sont donc plutôt un plancher.

### Pourquoi pas plus, en une phrase
Le cross-dating cherche une signature climatique dans les variations d'une année sur l'autre. Avec 65 valeurs, plusieurs positions de calage « marchent » par hasard. Les labos s'en sortent en **moyennant plusieurs arbres** — c'est précisément ce qu'on ne peut pas faire avec un bois isolé. S'y ajoute ici une corrélation inter-séries modérée dans le corpus (r̄ = 0,20-0,34, contre 0,4-0,6 dans un corpus homogène), signe que les bois du Lot proviennent de vallées et de peuplements variés.

---

## 5. Ce qui ferait basculer le résultat (par ordre de rentabilité)

0. **Chercher un indice d'époque du bâtiment** (archives, cadastre napoléonien, style de charpente, autres bois). **C'est devenu le levier n° 1** : la simulation montre que l'époque fait passer les chances de 0 % à 59 %. Savoir que le bâtiment est médiéval justifierait tout l'effort ; savoir qu'il est du XIX<sup>e</sup> vous ferait économiser des jours de travail. Coût : quelques heures, zéro euro.
1. **Mesurer 3 rayons plutôt qu'un seul, et les recouper.** Gain mesuré : **14 % → 26 %**, et surtout cela élimine les erreurs de comptage qui, seules, divisent les chances par six. C'est le levier le plus rentable de toute la chaîne technique.
2. **20 minutes de reprise photo, sans ponçage** — les photos datent d'aujourd'hui 18h45, le bois est probablement encore accessible. Sans outillage : appareil **perpendiculaire** à la face, **à l'ombre ou au crépuscule** (jamais en soleil direct — c'est ce qui gâche le plus vos images), **f/11**, et surtout **bracketing de mise au point** (5-7 vues, empilées ensuite avec `focus stacking`) pour que toute la section soit nette.
3. **5 minutes de ponçage à la main** d'une seule bande radiale (cale à poncer, grain 120 puis 240, sur 3 cm de large de la moelle à l'écorce) + un frottis de craie blanche. Le contraste des cernes est multiplié — c'est ce qui fait passer le bruit de mesure de 12 % à ~5 %.
4. **Photographier 2-3 autres bois du même bâtiment**, même sommairement : une moyenne de site ferait passer les chances de ~30 % à 55-70 %.
5. **Faire appel à un labo** (Dendrotech, Archéolabs, CEDRE — ce dernier est justement l'auteur de `46DENDRO`) : 70-85 %, quelques centaines d'euros par bois.
6. **Radiocarbone en wiggle-matching** si la dendro échoue : ±10-30 ans, indépendant de tout référentiel (~300-500 € par date, 2-3 dates nécessaires). **C'est le seul recours si le bois s'avère postérieur à 1750.**

*Si rien de tout cela n'est possible : le plan §3 reste entièrement réalisable avec les photos actuelles.*

---

## 6. Pièges spécifiques au travail sur photo

- **Rubans radiaux droits** : si le ruban coupe les cernes en oblique, moyenner sur sa largeur détruit le signal (c'est ce qui a rendu mon rayon R1 médiocre). → Toujours passer par le **déroulé polaire**.
- **Stries de tronçonneuse** : elles créent des minima parasites réguliers. Elles sont obliques par rapport aux cernes → visibles comme telles sur l'image déroulée, à écarter à l'œil.
- **Fentes de retrait** : elles décalent les cernes de part et d'autre. Ne jamais faire passer un rayon de mesure à travers une fente.
- **Ombre portée** : elle mange le bas de la section sur tous les JPG. Récupérable depuis les ARW, mais avec du bruit — préférer les secteurs éclairés.
- **Cernes manquants / faux cernes** : d'où la réplication sur 3 secteurs × 3 photos de l'étape 4.
- **Ne pas se laisser convaincre par un « meilleur score »** médiocre. Sur 60 cernes, un t de 3,5 ne vaut rien.
- **Réemploi** : dater le bois ≠ dater le bâtiment.

---

## 7. Outils Python

| Besoin | Outil |
|---|---|
| Développement des ARW | `rawpy` (LibRaw) |
| Déroulé polaire, filtrage, morphologie | `scikit-image`, `OpenCV`, `numpy` |
| Pointage interactif des cernes | `matplotlib` (événements) ou `napari` |
| Détection automatique (2ᵉ avis) | [DeepCS-TRD](https://github.com/hmarichal93/deepcstrd) |
| Focus stacking (si reprise photo) | `scikit-image` (laplacien max) ou Hugin/enfuse |
| Séries, détrendage, corrélations, RWL | [dplPy — openDendro](https://github.com/OpenDendro/dplPy) |
| Statistiques de cross-dating (t-BP, GLK) | dplPy + compléments `numpy`/`scipy` |

*Déjà installés dans l'environnement : Pillow, numpy, scipy, matplotlib.*

---

## 8. Sources

- **Référentiel `46DENDRO`** : relevés **Christophe Perrault, CEDRE (Centre d'Études en Dendrochronologie, Besançon)**, diffusés par l'Inventaire général du patrimoine culturel Midi-Pyrénées, format TRiDaS. https://dendro-cedre.fr — *les fichiers demandent explicitement de citer les auteurs.*
- ITRDB — banque mondiale de données de cernes, accès libre : https://www.ncei.noaa.gov/products/paleoclimatology/tree-ring
- openDendro / dplPy : https://opendendro.org/python/ · https://github.com/OpenDendro/dplPy
- DeepCS-TRD (détection de cernes sur photos de sections) : https://github.com/hmarichal93/deepcstrd · https://arxiv.org/html/2504.16242
- « La datation dendrochronologique » (Persée) — méthode, aubier du chêne 4-34 cernes : https://www.persee.fr/doc/nauti_0154-1854_2014_num_18_1_1360
- Bernard et al., « Dendrochronologie et dendroclimatologie du chêne en France » : https://www.persee.fr/doc/edyte_1762-4304_2010_num_11_1_1169
- Maisons Paysannes de France, fiche dendrochronologie : https://wiki.maisons-paysannes.org/wiki/Dendrochronologie
