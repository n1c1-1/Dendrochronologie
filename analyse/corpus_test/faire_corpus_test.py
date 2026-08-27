# -*- coding: utf-8 -*-
"""Fabrique un corpus synthetique, au format du referentiel.

Il ne remplace evidemment pas 46DENDRO pour dater une vraie poutre : il sert
a ce que les tests tournent chez quelqu'un qui n'a pas la base, et a verifier
que le calage retrouve une annee CONNUE.

Modele : un signal climatique commun a tous les arbres, une tendance d'age
propre a chacun, et du bruit individuel. C'est la structure que la
dendrochronologie exploite.
"""
import os
import numpy as np

ICI = os.path.dirname(os.path.abspath(__file__))
AN0, AN1 = 1200, 1700
RNG = np.random.default_rng(1200)

# Signal climatique commun. Il ne doit PAS etre lisse : la datation
# travaille sur la difference premiere, donc sur la variation d'une annee a
# l'autre. Un signal moyenne sur 3 ans perd justement cette part-la et le
# bruit individuel domine.
n = AN1-AN0+1
clim = RNG.normal(0, 1, n)

series = []
for k in range(36):
    lon = int(RNG.integers(70, 160))
    ori = int(RNG.integers(AN0, AN1-lon+1))
    a = ori-AN0
    age = np.arange(lon)
    tendance = 260*np.exp(-age/90.0)+55          # large jeune, etroit vieux
    part = RNG.uniform(0.55, 0.80)               # part du signal commun
    bruit = RNG.normal(0, 1, lon)
    sig = part*clim[a:a+lon]+(1-part)*bruit
    v = tendance*np.exp(0.30*sig)
    v = np.clip(np.round(v), 12, 3000).astype(int)
    series.append({"nom": f"Synth.{k+1:02d}", "ori": ori, "lon": lon, "vals": v})

lignes = ["    date : 01/01/2000"]
for s in series:
    lignes += [f". {s['nom']}",
               "    ESP     QU",
               f"    LON      {s['lon']}",
               "    POS        1",
               f"    ORI     {s['ori']}",
               f"    TER     {s['ori']+s['lon']-1}",
               "VALeur    NAT    "]
    v = list(s["vals"])
    for i in range(0, len(v), 10):
        bloc = "".join(f"{x:6d}" for x in v[i:i+10])
        lignes.append(bloc+("     ;    " if i+10 >= len(v) else " "))
    lignes.append(":")

p = os.path.join(ICI, "SYNTH001.txt")
open(p, "w", encoding="utf-8").write("\n".join(lignes)+"\n")
print(f"{len(series)} series synthetiques -> {p}")
print(f"   periode {min(s['ori'] for s in series)} - "
      f"{max(s['ori']+s['lon']-1 for s in series)}")
