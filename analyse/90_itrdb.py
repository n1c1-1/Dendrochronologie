"""Telecharge les chronologies de CHENE d'Europe de l'Ouest depuis l'ITRDB."""
import os, re, json, urllib.request, urllib.error
import numpy as np

BASE = "https://www.ncei.noaa.gov/pub/data/paleo/treering/measurements/europe/"
PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(PROJ, "referentiel_itrdb"); os.makedirs(DEST, exist_ok=True)
PREF = ("fran", "spai", "swit", "germ", "belg", "neth", "brit", "engl", "ital")

def get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": "dendro/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("latin-1", errors="replace")

print("liste des fichiers...")
html = get(BASE, 180)
tous = sorted(set(re.findall(r'href="([^"]+\.rwl)"', html)))
cand = [f for f in tous if f.startswith(PREF) and f.endswith("-noaa.rwl")]
print(f"  {len(tous)} fichiers, {len(cand)} candidats en Europe de l'Ouest")

cache = os.path.join(DEST, "especes.json")
ESP = json.load(open(cache)) if os.path.exists(cache) else {}
neufs = [f for f in cand if f not in ESP]
print(f"  {len(neufs)} entetes a lire")
for i, f in enumerate(neufs):
    try:
        txt = get(BASE+f, 45)
        m = re.search(r"#\s*Species_Name:\s*(.+)", txt)
        n = re.search(r"#\s*Species_Code:\s*(\S+)", txt)
        s = re.search(r"#\s*Site_Name:\s*(.+)", txt)
        ESP[f] = {"nom": (m.group(1).strip() if m else ""),
                  "code": (n.group(1).strip() if n else ""),
                  "site": (s.group(1).strip() if s else "")}
    except Exception as e:
        ESP[f] = {"nom": "", "code": "", "site": f"erreur {e}"}
    if (i+1) % 25 == 0:
        print(f"    {i+1}/{len(neufs)}"); json.dump(ESP, open(cache, "w"))
json.dump(ESP, open(cache, "w"))

chene = [f for f, d in ESP.items()
         if "quercus" in (d["nom"]+" "+d["code"]).lower() or
            d["code"].upper().startswith("QU")]
print(f"\n  {len(chene)} jeux de CHENE identifies")
par_pays = {}
for f in chene:
    par_pays[f[:4]] = par_pays.get(f[:4], 0)+1
print(f"  par pays : {par_pays}")

print("\ntelechargement des mesures...")
ok = 0
for f in chene:
    plain = f.replace("-noaa.rwl", ".rwl")
    dst = os.path.join(DEST, plain)
    if os.path.exists(dst) and os.path.getsize(dst) > 200:
        ok += 1; continue
    try:
        open(dst, "w", encoding="latin-1").write(get(BASE+plain, 60))
        ok += 1
    except Exception as e:
        print(f"   echec {plain} : {e}")
print(f"  {ok} fichiers .rwl disponibles dans referentiel_itrdb/")
json.dump({f: ESP[f] for f in chene}, open(os.path.join(DEST, "chene.json"), "w"),
          indent=1)
