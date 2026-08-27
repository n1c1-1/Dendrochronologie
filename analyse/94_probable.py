"""Resultat le plus PROBABLE : distribution de probabilite sur l'annee de fin.

On n'exige plus de franchir un seuil. On agrege l'ensemble des indices
(concordances, GLK, t) sur toutes les variantes et rognages, on en fait une
vraisemblance, et on donne les annees les plus probables avec leur poids.
"""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
MINOV, TS = 45, 3.5

def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p), "name": b.splitlines()[0].strip()}
        for k in ("ESP", "LON", "ORI", "AUB"):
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
NOMS = [s["name"] for s in S]; FILES = np.array([s["file"] for s in S])

def diflog(v):
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])

IDX = np.full((NY, len(S)), np.nan); SGN = np.full((NY, len(S)), np.nan)
for j, s in enumerate(S):
    a = int(s["ORI"])-Y0; v = np.asarray(s["vals"], float)
    b = diflog(v); IDX[a:a+len(b), j] = b
    d = np.sign(np.diff(v)); SGN[a:a+len(d), j] = d
MSK = np.isfinite(IDX); IDX0 = np.nan_to_num(IDX)
MSG = np.isfinite(SGN); SGN0 = np.nan_to_num(SGN)

def balayage(w):
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    nb = np.zeros(NY); glm = np.zeros(NY); tmx = np.zeros(NY); ns = np.zeros(NY)
    for o in range(NY-n+1):
        M = MSK[o:o+n] & mx[:, None]
        cnt = M.sum(axis=0).astype(float)
        good = cnt >= MINOV
        if good.sum() < 3: continue
        Y = IDX0[o:o+n]*M; Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
        num = cnt*sxy - sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)
                      * np.maximum(cnt*syy-sy_**2, 1e-12))
        r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
        G = MSG[o:o+m1]
        eg = (SGN0[o:o+m1] == sx[:, None])
        tie = (SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*G
        tot = G.sum(axis=0)
        glk = np.where(tot > 25, 100.0*acc.sum(axis=0)/np.maximum(tot, 1), 50.0)
        hit = good & (t >= TS)
        nb[o] = hit.sum(); ns[o] = good.sum()
        tmx[o] = t[good].max() if good.any() else 0
        glm[o] = glk[hit].mean() if hit.any() else glk[good].mean()
    return nb, ns, glm, tmx

P = json.load(open(os.path.join(WORK, "projets", "rayon_1.json")))
pos = np.array(P["positions_cm"], float)
dou = np.array(P.get("douteux", [False]*len(pos)), bool)
idx_d = list(map(int, np.flatnonzero(dou)))
VAR = [c for k in range(len(idx_d)+1) for c in itertools.combinations(idx_d, k)]
def serie(ret, d0, d1):
    keep = np.ones(len(pos), bool)
    for i in ret: keep[i] = False
    p = pos[keep]; p = p[d0:len(p)-d1] if d1 else p[d0:]
    return np.diff(p)*10

# vraisemblance cumulee par ANNEE DU DERNIER CERNE MESURE
POIDS = np.zeros(NY+200)
detail = {}
print("agregation de toutes les analyses...")
for c in VAR:
    for d0 in (0, 5, 10, 15):
        for d1 in (0, 3, 6):
            w = serie(c, d0, d1)
            if len(w) < 48: continue
            nb, ns, glm, tmx = balayage(w)
            ok = ns >= 5
            if not ok.any(): continue
            # vraisemblance : concordances au-dela du hasard x qualite GLK
            v = np.where(ok, np.maximum(nb-1.0, 0)*np.maximum(glm-55.0, 0)/10.0, 0)
            if v.max() <= 0: continue
            v = v/v.sum()
            # decalage : l'annee du dernier cerne MESURE (avant rognage externe)
            for o in np.flatnonzero(v > 0):
                fin = Y0+o+len(w)+d1
                if 0 <= fin-Y0 < len(POIDS):
                    POIDS[fin-Y0] += v[o]
                    detail.setdefault(fin, []).append((float(nb[o]), float(glm[o]),
                                                       float(tmx[o]), list(c), d0, d1))

POIDS = POIDS/POIDS.sum()
ans = np.arange(Y0, Y0+len(POIDS))
# lissage a +/-2 ans : une erreur de comptage residuelle decale de 1-2
from scipy.ndimage import uniform_filter1d
LISSE = uniform_filter1d(POIDS, 5)
LISSE = LISSE/LISSE.sum()

top = np.argsort(LISSE)[::-1]
print(f"\n=== ANNEES LES PLUS PROBABLES pour le DERNIER CERNE MESURE ===")
print(f"{'rang':>5}{'annee':>7}{'probabilite':>13}{'nb max':>8}{'GLK max':>9}")
vus = []
for i in top:
    a = int(ans[i])
    if any(abs(a-v) <= 6 for v in vus): continue
    vus.append(a)
    d = detail.get(a, [])
    nbm = max((x[0] for x in d), default=0); glm_ = max((x[1] for x in d), default=0)
    print(f"{len(vus):>5}{a:>7}{100*LISSE[i]:>12.1f}%{nbm:>8.0f}{glm_:>9.1f}")
    if len(vus) >= 6: break

best = int(ans[top[0]])
masse = float(LISSE[max(0, top[0]-10):top[0]+11].sum())
print(f"\n=== RESULTAT LE PLUS PROBABLE ===")
print(f"  dernier cerne mesure : {best}  (+/-10 ans : {100*masse:.0f} % de la masse)")
n_mes = len(pos)
print(f"  serie de {n_mes} cernes -> premier cerne vers {best-n_mes+1}")
print(f"\n  aubier du chene en France : 4 a 34 cernes (mediane ~15)")
print(f"  -> abattage probable entre {best+4} et {best+34}, "
      f"le plus vraisemblable vers {best+15}")

json.dump({"annee_derniere_mesuree": best, "masse_pm10": masse,
           "top": [int(a) for a in vus],
           "prob": [float(LISSE[np.where(ans == a)[0][0]]) for a in vus],
           "abattage_min": best+4, "abattage_max": best+34,
           "abattage_probable": best+15},
          open(os.path.join(WORK, "probable.json"), "w"), indent=1)

fig, ax = plt.subplots(figsize=(16, 5))
m = (ans >= 1050) & (ans <= 1900)
ax.fill_between(ans[m], 0, 100*LISSE[m], color="#3b6ea5", alpha=.85)
ax.axvline(best, color="#c1443c", lw=2)
ax.annotate(f"{best}", (best, 100*LISSE[top[0]]), color="#c1443c",
            fontweight="bold", fontsize=13, xytext=(6, 2),
            textcoords="offset points")
ax.set_xlabel("annee du dernier cerne mesure")
ax.set_ylabel("probabilite (%)"); ax.grid(alpha=.3)
ax.set_title("Poutre 3 — vraisemblance agregee sur toutes les analyses (Lot)",
             fontweight="bold")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "probable.png"), dpi=115)
print("-> diagnostic/probable.png")
