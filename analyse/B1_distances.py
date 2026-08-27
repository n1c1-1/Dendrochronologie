# -*- coding: utf-8 -*-
"""Distance de chaque site du referentiel a la batisse etudiee.

Un accord fort avec un site proche ne vaut pas la meme chose qu'un accord
fort avec un site lointain : le signal des cernes est climatique, donc
regional. Cette table sert a lire les concordances avec cette nuance.

Les coordonnees viennent des fichiers TRiDaS eux-memes, pas d'un tableur
annexe : le depot reste ainsi autonome.

    python analyse/B1_distances.py
-> referentiel/distances.json
"""
import glob, json, math, os, re, xml.etree.ElementTree as ET

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(RACINE, "referentiel", "46DENDRO")
NS = {"t": "http://www.tridas.org/1.2.2", "gml": "http://www.opengis.net/gml"}

# Le Buisson-de-Cadouin (24480), Dordogne
LAT0, LON0 = 44.8375, 0.9200

def distance(lat, lon):
    R = 6371.0
    p1, p2 = math.radians(LAT0), math.radians(lat)
    dp, dl = p2-p1, math.radians(lon-LON0)
    a = math.sin(dp/2)**2+math.cos(p1)*math.cos(p2)*math.sin(dl/2)**2
    return 2*R*math.asin(math.sqrt(a))

sites = {}
for p in sorted(glob.glob(os.path.join(D, "*.xml"))):
    try:
        r = ET.parse(p).getroot()
    except Exception:
        continue
    pr = r.find("t:project", NS)
    if pr is None: continue
    titre = (pr.findtext("t:title", "", NS) or "").strip()
    ville = ""
    pos = None
    for e in pr.iter():
        if e.tag.endswith("}cityOrTown") and e.text and not ville:
            ville = e.text.strip()
        if e.tag.endswith("}pos") and e.text and pos is None:
            v = [float(x) for x in e.text.split()]
            if len(v) >= 2: pos = v[:2]
    if pos is None: continue
    lat, lon = pos                      # TRiDaS/GML : latitude puis longitude
    if not (41 <= lat <= 52 and -6 <= lon <= 10):   # hors de France : inverse
        lat, lon = lon, lat
    sites[os.path.basename(p).replace(".xml", ".txt")] = {
        "site": titre, "ville": ville, "lat": lat, "lon": lon,
        "km": round(distance(lat, lon), 1)}

if not sites:
    raise SystemExit("aucune coordonnee trouvee dans les fichiers TRiDaS")

out = {"origine": {"code_postal": "24480", "commune": "Le Buisson-de-Cadouin",
                   "lat": LAT0, "lon": LON0},
       "sites": sites}
p = os.path.join(RACINE, "referentiel", "distances.json")
json.dump(out, open(p, "w", encoding="utf-8"), indent=1, ensure_ascii=False)

km = sorted(s["km"] for s in sites.values())
print(f"{len(sites)} sites localises")
print(f"   le plus proche : {min(km):.0f} km, le plus loin : {max(km):.0f} km, "
      f"mediane {km[len(km)//2]:.0f} km")
print(f"\n{'site':<52}{'ville':<16}{'km':>6}")
for f, s in sorted(sites.items(), key=lambda x: x[1]["km"]):
    print(f"   {s['site'][:49]:<52}{s['ville'][:15]:<16}{s['km']:>6.0f}")
print(f"\n-> {os.path.relpath(p, RACINE)}")
