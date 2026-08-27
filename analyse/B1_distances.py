# -*- coding: utf-8 -*-
"""Distance entre un lieu et chaque site du referentiel.

Le signal des cernes est climatique, donc regional : un accord fort avec un
site proche ne vaut pas la meme chose qu'un accord fort avec un site
lointain. Cette table sert a lire les concordances avec cette nuance, et a
verifier avant toute datation que le referentiel couvre bien votre region.

Les coordonnees viennent des fichiers TRiDaS eux-memes, pas d'un tableur
annexe : le depot reste ainsi autonome.

    python analyse/B1_distances.py                 # etendue du referentiel
    python analyse/B1_distances.py 44.84 0.92      # distances a un lieu
-> referentiel/distances.json
"""
import glob, json, math, os, sys, xml.etree.ElementTree as ET

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.environ.get("DENDRO_CORPUS") or os.path.join(RACINE, "referentiel",
                                                    "46DENDRO")
NS = {"t": "http://www.tridas.org/1.2.2", "gml": "http://www.opengis.net/gml"}

# Ordre des deux nombres dans <gml:pos>. Le corpus 46DENDRO ecrit la
# LONGITUDE en premier, contrairement a la convention GML pour WGS84. Aucune
# heuristique ne peut trancher entre 1.654/44.504 et 44.504/1.654, les deux
# etant des couples valides : l'hypothese est donc affichee, pas devinee.
ORDRE_POS = "lon,lat"


def km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp, dl = p2-p1, math.radians(lon2-lon1)
    a = math.sin(dp/2)**2+math.cos(p1)*math.cos(p2)*math.sin(dl/2)**2
    return 2*R*math.asin(math.sqrt(a))


def sites_du_corpus(dossier=D):
    """rend {fichier de mesures: {site, ville, lat, lon}}

    Voir ORDRE_POS si les coordonnees sortent aberrantes avec un autre corpus.
    """
    out = {}
    for p in sorted(glob.glob(os.path.join(dossier, "*.xml"))):
        try:
            r = ET.parse(p).getroot()
        except Exception:
            continue
        pr = r.find("t:project", NS)
        if pr is None: continue
        ville, pos = "", None
        for e in pr.iter():
            if e.tag.endswith("}cityOrTown") and e.text and not ville:
                ville = e.text.strip()
            if e.tag.endswith("}pos") and e.text and pos is None:
                v = [float(x) for x in e.text.split()]
                if len(v) >= 2: pos = v[:2]
        if pos is None: continue
        lon, lat = pos if ORDRE_POS == "lon,lat" else pos[::-1]
        if abs(lat) > 90:               # impossible : l'ordre etait l'autre
            lat, lon = lon, lat
        out[os.path.basename(p).replace(".xml", ".txt")] = {
            "site": (pr.findtext("t:title", "", NS) or "").strip(),
            "ville": ville, "lat": lat, "lon": lon}
    return out


def distances(lat, lon, dossier=D):
    s = sites_du_corpus(dossier)
    for v in s.values():
        v["km"] = round(km(lat, lon, v["lat"], v["lon"]), 1)
    return s


if __name__ == "__main__":
    sites = sites_du_corpus()
    if not sites:
        raise SystemExit(f"aucune coordonnee trouvee dans {D}")

    if len(sys.argv) >= 3:
        lat, lon = float(sys.argv[1]), float(sys.argv[2])
        for v in sites.values():
            v["km"] = round(km(lat, lon, v["lat"], v["lon"]), 1)
        d = sorted(v["km"] for v in sites.values())
        print(f"{len(sites)} sites du referentiel, vus depuis {lat}, {lon}")
        print(f"   le plus proche {min(d):.0f} km, mediane "
              f"{d[len(d)//2]:.0f} km, le plus loin {max(d):.0f} km")
        if min(d) > 300:
            print("   ATTENTION : le referentiel est loin de ce lieu, "
                  "les datations y seront peu fiables")
        print(f"\n{'site':<50}{'ville':<16}{'km':>6}")
        for f, v in sorted(sites.items(), key=lambda x: x[1]["km"]):
            print(f"   {v['site'][:47]:<50}{v['ville'][:15]:<16}{v['km']:>6.0f}")
        sortie = {"origine": {"lat": lat, "lon": lon}, "sites": sites}
    else:
        lats = [v["lat"] for v in sites.values()]
        lons = [v["lon"] for v in sites.values()]
        c = (sum(lats)/len(lats), sum(lons)/len(lons))
        ray = max(km(c[0], c[1], v["lat"], v["lon"]) for v in sites.values())
        print(f"{len(sites)} sites, centres sur {c[0]:.3f} N, {c[1]:.3f} E"
              f"   (ordre lu dans <gml:pos> : {ORDRE_POS})")
        print(f"   etendue : {ray:.0f} km autour de ce centre")
        villes = sorted({v["ville"] for v in sites.values() if v["ville"]})
        print(f"   communes : {', '.join(villes)}")
        print("\nPour vos propres coordonnees :")
        print("   python analyse/B1_distances.py <latitude> <longitude>")
        sortie = {"centre": {"lat": c[0], "lon": c[1], "rayon_km": round(ray)},
                  "sites": sites}

    p = os.path.join(RACINE, "referentiel", "distances.json")
    json.dump(sortie, open(p, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False)
    print(f"\n-> {os.path.relpath(p, RACINE)}")
