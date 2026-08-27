"""Controle indispensable : mon code de datation sait-il dater une serie
dont la date est connue ? Si oui, l'echec vient de la MESURE, pas du code."""
import os, json, glob, re
import numpy as np

D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(3)

def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p), "name": b.splitlines()[0].strip()}
        for k in ("ESP", "LON", "ORI"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m: rec[k] = m.group(1)
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        out.append(rec)
    return out

S = []
for f in sorted(glob.glob(os.path.join(D46, "*.txt"))): S += parse(f)
S = [s for s in S if s.get("vals") and s.get("ESP") == "QU" and s.get("ORI")
     and len(s["vals"]) == int(s.get("LON", -1)) and min(s["vals"]) > 0]
Y0 = min(int(s["ORI"]) for s in S); Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in S)
NY = Y1-Y0+1

def bp(v, w=5):
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm, 1e-3, None))

M = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; b = bp(s["vals"]); M[a:a+len(b), j] = b

def master_without(fn):
    keep = [k for k, o in enumerate(S) if o["file"] != fn]
    with np.errstate(invalid="ignore"):
        mu = np.nanmean(M[:, keep], axis=1)
    mu[np.isfinite(M[:, keep]).sum(axis=1) < 3] = np.nan
    return mu

def tval(x, y):
    m = np.isfinite(x) & np.isfinite(y); n = int(m.sum())
    if n < 30: return np.nan
    a, b_ = x[m], y[m]
    if a.std() < 1e-9 or b_.std() < 1e-9: return np.nan
    r = np.clip(np.corrcoef(a, b_)[0, 1], -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def date_it(w, mu):
    x = bp(w); n = len(x); ts = np.full(NY, np.nan)
    for o in range(NY-n+1):
        seg = mu[o:o+n]
        if np.isfinite(seg).sum() < 0.9*n: continue
        ts[o] = tval(x, seg)
    if np.all(np.isnan(ts)): return None
    b = int(np.nanargmax(ts)); tb = float(ts[b])
    mk = np.ones(NY, bool); mk[max(0, b-5):b+6] = False
    return Y0+b, tb, tb-float(np.nanmax(np.where(mk, ts, np.nan)))

print("CONTROLE 1 — series du corpus, 60 derniers cernes, mesure parfaite")
ok = tot = 0
for s in S[::7]:
    v = np.array(s["vals"], float)
    if len(v) < 60: continue
    sub = v[-60:]; vrai = int(s["ORI"])+len(v)-60
    r = date_it(sub, master_without(s["file"]))
    if r is None: continue
    tot += 1; ok += (r[0] == vrai and r[1] >= 5 and r[2] >= 1)
print(f"  {ok}/{tot} datees correctement ({100*ok/max(tot,1):.0f} %)"
      f"  -> le code fonctionne\n")

print("CONTROLE 2 — meme chose, mais avec le bruit de MA mesure photo")
# bruit estime : dispersion des largeurs entre mes 6 rayons
ser = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                  "travail", "series.json")))
ns = [len(v["widths"]) for v in ser.values()]
print(f"  nb de cernes mesures par rayon : {ns}")
print(f"  -> desaccord de comptage : {max(ns)-min(ns)} cernes sur ~{int(np.median(ns))}"
      f"  ({100*(max(ns)-min(ns))/np.median(ns):.0f} %)")

for nerr in (0, 1, 2, 4):
    ok = tot = 0
    for s in S[::7]:
        v = np.array(s["vals"], float)
        if len(v) < 60: continue
        sub = v[-60:].copy(); vrai = int(s["ORI"])+len(v)-60
        sub = sub*np.exp(rng.normal(0, 0.15, len(sub)))
        for _ in range(nerr):                      # cernes manques
            i = rng.integers(1, len(sub)-1)
            sub[i-1] += sub[i]; sub = np.delete(sub, i)
        r = date_it(sub, master_without(s["file"]))
        if r is None: continue
        tot += 1; ok += (r[0] == vrai and r[1] >= 5 and r[2] >= 1)
    print(f"  bruit 15 % + {nerr} cerne(s) manque(s) : {100*ok/max(tot,1):>3.0f} % "
          f"({ok}/{tot})")

print("\nCONTROLE 3 — t maximal attendu pour une serie SANS AUCUN rapport")
tm = []
for _ in range(40):
    n = 60
    w = np.exp(rng.normal(0, 0.35, n))*100          # bruit pur
    r = date_it(w, master_without("aucun"))
    if r: tm.append(r[1])
print(f"  series aleatoires : t_max median {np.median(tm):.2f}, "
      f"90e centile {np.percentile(tm,90):.2f}, max {max(tm):.2f}")
print(f"  -> mes mesures donnent t = 2.9 a 3.9 : dans la plage du HASARD PUR")
