# Jeu d'images d'exemple

`sample03/` contient les quatre photographies d'une poutre de chêne, prises
selon la marche à suivre décrite dans le [README](../README.md) : appareil
fixé sur pied, immobile entre les prises.

| fichier | rôle |
|---|---|
| `DSC03738.JPG` | **avec la règle** — sert à l'échelle, à exclure de la fusion |
| `DSC03739.JPG` | éclairage rasant, direction 1 |
| `DSC03740.JPG` | éclairage rasant, direction 2 |
| `DSC03741.JPG` | éclairage rasant, direction 3 |

C'est la **poutre 3** de l'[étude de cas](../ETUDE_DE_CAS.md) : environ 74
cernes, croissance lente (1,24 mm par cerne en moyenne), datée 1439 pour son
dernier cerne mesuré. La moelle se trouve à la graduation 16 de la règle.

## Pour refaire le travail

```bash
python analyse/74_gui.py
```

Puis « Nouveau dossier d'images… », pointez `exemples/sample03`, désignez
`DSC03738` comme vue à la règle et excluez-la de la fusion. La suite est
décrite dans le README.

## Résolution

Ces images sont **réduites à 4000 px de large**, contre 9504 px en sortie
d'appareil, et recompressées : 9 Mo au lieu de 490 Mo. C'est le compromis qui
permet de les distribuer avec le code.

À cette taille, l'échelle tombe à environ 208 px/cm, soit une vingtaine de
pixels par cerne sur cette poutre à croissance lente — assez pour refaire la
mesure en zoomant, mais moins confortable que l'original. Une poutre à cernes
larges y sera bien plus facile à lire.

Les originaux, RAW et JPEG pleine résolution, ne sont pas distribuables ici :
les quatre dossiers de prises de vue du projet pèsent 3,3 Go à eux seuls.
