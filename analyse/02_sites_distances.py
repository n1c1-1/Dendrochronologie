"""[PERIME] Remplace par B1_distances.py, qui lit les coordonnees dans les
fichiers TRiDaS au lieu du tableur total.xlsx. Ce dernier n'est pas dans le
depot : c'etait une feuille de travail personnelle, pas une donnee de la base.
"""
import openpyxl, os, math
from collections import defaultdict

d = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
wb = openpyxl.load_workbook(os.path.join(d, "total.xlsx"), read_only=True)
ws = wb["Feuil1"]
it = ws.iter_rows(values_only=True); next(it)

# 24480 Le Buisson-de-Cadouin / Cadouin, Dordogne
LAT0, LON0 = 44.8375, 0.9200

def dist(lat, lon):
    R = 6371.0
    p1, p2 = math.radians(LAT0), math.radians(lat)
    dp = p2 - p1; dl = math.radians(lon - LON0)
    a = math.sin(dp/2)**2 + math.cos(p1)*math.cos(p2)*math.sin(dl/2)**2
    return 2*R*math.asin(math.sqrt(a))

sites = defaultdict(lambda: {"n": 0, "taxa": set(), "y0": 9999, "y1": -9999, "pos": None,
                             "period": None, "city": None, "desc": None})
for r in it:
    title = r[0]
    if not title: continue
    s = sites[title]
    s["n"] += 1
    if r[31]: s["taxa"].add(str(r[31]))
    if r[21] and not s["pos"]: s["pos"] = r[21]
    if r[25]: s["city"] = r[25]
    if r[13]: s["period"] = r[13]
    if r[7] and not s["desc"]: s["desc"] = str(r[7])[:70]
    for c in (46, 49):
        try:
            y = int(r[c])
            s["y0"] = min(s["y0"], y); s["y1"] = max(s["y1"], y)
        except (TypeError, ValueError): pass
wb.close()

print(f"{'site':<40}{'km/24480':>9}{'cernes':>8}{'periode':>14}  essence")
rows = []
for t, s in sites.items():
    km = None
    if s["pos"]:
        try:
            a, b = str(s["pos"]).split()
            km = dist(float(b), float(a))   # pos = "lon lat"
        except Exception: pass
    rows.append((km if km is not None else 9e9, t, s, km))
rows.sort()
tot = 0
for _, t, s, km in rows:
    per = f"{s['y0']}-{s['y1']}" if s["y0"] < 9999 else "?"
    tx = ",".join(sorted(x[:12] for x in s["taxa"])) or "?"
    kms = f"{km:.0f}" if km is not None else "?"
    print(f"{t[:39]:<40}{kms:>9}{s['n']:>8}{per:>14}  {tx}")
    tot += s["n"]
print(f"\n{len(rows)} sites, {tot} cernes")
ds = [k for k, *_ in rows if k < 9e8]
if ds:
    print(f"distance a 24480 : min {min(ds):.0f} km, mediane {sorted(ds)[len(ds)//2]:.0f} km, max {max(ds):.0f} km")
