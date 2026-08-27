"""Parse le corpus 46DENDRO (format francais type CEDRE/Besancon) et
evalue sa couverture pour le cross-dating."""
import os, glob, re, json
import numpy as np

D = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")

def parse(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    # chaque serie commence par une ligne ". NOM"
    blocks = re.split(r"(?m)^\.\s+", txt)
    out = []
    for b in blocks[1:]:
        lines = b.splitlines()
        name = lines[0].strip()
        rec = {"name": name, "file": os.path.basename(path)}
        # champs cles
        for k in ("ESP", "LON", "POS", "ORI", "TER", "AUB", "CAM", "MOE"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m:
                rec[k] = m.group(1)
        rec["CAM"] = "CAM" in rec and True or bool(re.search(r"(?m)^\s*CAM\s*$", b))
        # valeurs : apres "VALeur" jusqu'au ';'
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m:
            vals = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
            rec["vals"] = vals
        out.append(rec)
    return out

series = []
for f in sorted(glob.glob(os.path.join(D, "*.txt"))):
    series += parse(f)

print(f"=== CORPUS 46DENDRO ===")
print(f"fichiers .txt        : {len(glob.glob(os.path.join(D,'*.txt')))}")
print(f"series trouvees      : {len(series)}")

ok = [s for s in series if s.get("vals")]
print(f"series avec mesures  : {len(ok)}")

# coherence LON vs nb valeurs
bad = [s for s in ok if s.get("LON") and int(s["LON"]) != len(s["vals"])]
print(f"incoherences LON/nb  : {len(bad)}")

esp = {}
for s in ok:
    esp[s.get("ESP", "?")] = esp.get(s.get("ESP", "?"), 0) + 1
print(f"especes              : {esp}")

dated = [s for s in ok if s.get("ORI") and s.get("TER")]
print(f"series datees (ORI/TER): {len(dated)}")

lons = np.array([len(s["vals"]) for s in ok])
print(f"longueur des series  : min={lons.min()} med={int(np.median(lons))} "
      f"moy={lons.mean():.0f} max={lons.max()}")
print(f"total cernes mesures : {lons.sum()}")
print(f"series >= 60 cernes  : {(lons>=60).sum()}   >=80 : {(lons>=80).sum()}   >=100 : {(lons>=100).sum()}")

if dated:
    ori = np.array([int(s["ORI"]) for s in dated])
    ter = np.array([int(s["TER"]) for s in dated])
    print(f"\ncouverture temporelle: {ori.min()} -> {ter.max()}")
    # profondeur d'echantillonnage par annee
    years = np.arange(ori.min(), ter.max()+1)
    depth = np.zeros(len(years), int)
    for o, t in zip(ori, ter):
        depth[(years>=o)&(years<=t)] += 1
    print(f"profondeur max       : {depth.max()} series (annee {years[depth.argmax()]})")
    print(f"annees avec >=5 series : {(depth>=5).sum()} / {len(years)}")
    print(f"annees avec >=10 series: {(depth>=10).sum()}")
    print("\nprofondeur par demi-siecle:")
    for a in range(int(np.floor(ori.min()/50)*50), int(ter.max())+1, 50):
        m = (years>=a)&(years<a+50)
        if m.sum():
            print(f"  {a}-{a+49}: moy {depth[m].mean():5.1f} series   max {depth[m].max():3d}")

aub = [s for s in ok if s.get("AUB")]
print(f"\nseries avec aubier (AUB): {len(aub)}")

json.dump([{k: v for k, v in s.items()} for s in ok],
          open(os.path.join(os.path.dirname(D), "corpus46.json"), "w"), indent=0)
print("\n-> corpus46.json ecrit")
