# Poutre 2 (bâtiment de date approximativement connue) — résultat

**Photos :** `sample02/` (1 vue), `sample02/light/` (3 éclairages), `sample02/scale/` (2 vues avec kutch)
**Échelle :** 210 × 180 mm mesurés au mètre → **30 px/mm**
**Date :** 22 août 2026

---

## Conclusion

> ## Datation impossible : l'arbre n'a pas assez de cernes.
> Largeur moyenne des cernes : **3,8 à 5 mm**. Rayon maximal : **158 mm**.
> → **environ 40 à 45 cernes au total.**
> Le minimum praticable pour un cross-dating est de 50 cernes, et ma propre calibration donne seulement 13 % de réussite à 50. À 42, ce n'est pas une question de méthode : la série est trop courte, point.

Ce n'est pas un échec de traitement d'image comme sur la poutre 1. Ici la mesure a réussi — c'est le résultat de la mesure qui exclut la datation.

---

## Comment on y est arrivé

Mon détecteur automatique n'a jamais trouvé de point de fonctionnement stable : il oscillait entre 66 et 562 cernes selon un seuil. **C'est la lecture visuelle de l'utilisateur qui a tranché**, en marquant les limites de cernes à la main sur la planche de comptage.

Repères relevés à l'œil sur le rayon −140° : **11,0 / 14,9 / 19,3 / 23,3 / 26,1 mm**
→ espacements 3,9 / 4,4 / 4,0 / 2,8 mm → **moyenne 3,78 mm**.

Vérification indépendante à fort grossissement (90 px/mm) : bandes claires à ~8, 11, 15 mm puis 20, 24, 27 mm puis 32, 38 mm. Même espacement.

**Mon erreur :** je comptais une douzaine de lignes là où il y a 5 cernes. Je prenais les **rayons ligneux** (les fines lignes radiales du chêne, espacées de 1 à 2 mm) pour des limites de cernes. Toutes mes détections « plausibles » à 1,3–1,6 mm mesuraient en réalité les rayons, pas les cernes.

Mesure automatique une fois la contrainte posée (cerne ≥ 2 mm) :

| Angle | Bord (mm) | Cernes | Largeur moyenne | CV |
|---|---|---|---|---|
| −160° | 173 | 23 | 5,3 mm | 0,72 |
| −140° | 173 | 31 | 4,9 mm | 0,70 |
| −100° | 173 | 29 | 5,2 mm | 0,55 |
| −80° | 173 | 29 | 5,2 mm | 0,45 |

---

## Ce que ce bois dit quand même du bâtiment

C'est le vrai résultat exploitable, et il est solide.

**Du chêne à 3,8–5 mm par cerne, c'est une croissance très rapide.** Le chêne de futaie utilisé dans la charpente médiévale tourne autour de **1 à 1,5 mm par cerne** — c'est d'ailleurs pourquoi ces bois-là portent 100 à 200 cernes et se datent bien. Une croissance 3 à 4 fois plus rapide correspond à un arbre **poussé au large** : arbre de haie, de lisière, de bosquet ou de jeune peuplement vigoureux.

S'y ajoute la morphologie : une poutre de 21 × 18 cm **contenant la moelle**, avec l'aubier et des restes d'écorce sur le pourtour. C'est un **tronc entier équarri**, pas une pièce débitée dans une grume de futaie.

Ces deux traits ensemble — croissance rapide, tronc entier de ~40 ans — sont caractéristiques d'une **charpente de bâtiment rural utilisant du bois local pris sur place**, et non d'un chantier approvisionné en bois de futaie sélectionné. Dans le Sud-Ouest, ce mode de construction est surtout **moderne à contemporain (XVIII<sup>e</sup>–XX<sup>e</sup> siècle)**.

C'est une contrainte, pas une date. Mais elle est indépendante et défendable.

---

## Ce qui expliquerait aussi la poutre 1

Même profil : petit bois rond de 12–16 cm avec moelle et écorce, ~60 cernes estimés. Si sa croissance est comparable, elle est du même type de bâti — et, elle aussi, hors de portée de la dendrochronologie.

---

## Si vous voulez vraiment une date

La dendrochronologie est close sur ces deux bois : trop peu de cernes.

1. **Chercher une poutre à croissance lente** dans le même bâtiment : une pièce de forte section, sans moelle, à cernes serrés (visibles à moins de 2 mm à l'œil). Si elle existe, elle portera 100+ cernes et sera datable — les chances remontent aux 26–35 % établis, et 50–59 % si le bois est médiéval.
2. **Radiocarbone en wiggle-matching** : ±10 à 30 ans, indépendant du nombre de cernes. ~300–500 € la date, 2 à 3 dates nécessaires. C'est la seule voie sur ces bois-ci.
3. Les archives et le cadastre napoléonien restent, ici encore, le meilleur rapport effort/résultat.

---

## Acquis techniques réutilisables

- Fusion multi-éclairages validée (contraste 0,126 contre 0,122 pour la meilleure vue seule) — le protocole des 3 lampes fonctionne, gardez-le.
- Échelle : 30 px/mm sur ces prises de vue.
- Référentiel du Lot converti au format Tucson, chaîne de datation validée à 33 % sur séries connues, règle de décision calibrée.
- DeepCS-TRD installé et fonctionnel (correctifs Shapely 2 documentés).
- **Leçon de méthode :** ne jamais régler un détecteur de cernes sans un comptage humain de référence. Les rayons ligneux du chêne miment parfaitement des cernes fins.
