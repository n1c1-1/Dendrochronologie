"""Deux rayons : accord entre eux, serie moyenne, puis datation.

1. correlation des deux series (test de repetabilite du pointage)
2. appariement cerne par cerne -> serie moyenne, moins bruitee
3. datation de la moyenne et de chaque rayon sur le corpus du Lot
"""
import os, json, glob, re, itertools
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(PROJ, "travail4"); DIAG = os.path.join(PROJ, "diagnostic")
D46 = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
MINOV, TS = 45, 3.5
rng = np.random.default_rng(808)

PJ = sorted(glob.glob(os.path.join(WORK, "projets", "*.json")))
R = []
for f in PJ:
    d = json.load(open(f))
    R.append(dict(nom=d["nom"], pos=np.array(d["positions_cm"], float),
                  dou=np.array(d.get("douteux", []), bool)))
    print(f"{d['nom']:<24} {len(d['positions_cm'])} cernes, "
          f"{int(sum(d.get('douteux', [])))} douteux")
A, B = R[1], R[0] if R[1]["nom"] == "rayon_1" else (R[0], R[1])
A, B = R[[i for i, r in enumerate(R) if r["nom"] == "rayon_1"][0]], \
       R[[i for i, r in enumerate(R) if r["nom"] != "rayon_1"][0]]
wA = np.diff(A["pos"])*10; wB = np.diff(B["pos"])*10
print(f"\nA = {A['nom']} : {len(wA)} largeurs | B = {B['nom']} : {len(wB)} largeurs")

def bpi(v, n=5):
    v = np.asarray(v, float); mm = np.convolve(v, np.ones(n)/n, mode="same")
    for i in range(n//2):
        mm[i] = v[:i+n//2+1].mean(); mm[-(i+1)] = v[-(i+n//2+1):].mean()
    return np.log(np.clip(100*v/mm, 1e-3, None))

# ---------- 1. accord entre les deux rayons ----------
xa, xb = bpi(wA), bpi(wB)
best = (-2, 0)
for lag in range(-12, 13):
    u, v = (xa, xb[lag:]) if lag >= 0 else (xa[-lag:], xb)
    n = min(len(u), len(v))
    if n < 40: continue
    r = float(np.corrcoef(u[:n], v[:n])[0, 1])
    if r > best[0]: best = (r, lag)
r_ab, lag = best
print(f"\n=== ACCORD ENTRE LES DEUX RAYONS ===")
print(f"  correlation maximale : r = {r_ab:.3f} au decalage {lag:+d}")
# niveau de hasard
sim = []
for _ in range(400):
    u = bpi(np.exp(rng.normal(0, .5, len(wA)))*127)
    v = bpi(np.exp(rng.normal(0, .5, len(wB)))*127)
    bb = -2
    for lg in range(-12, 13):
        p, q = (u, v[lg:]) if lg >= 0 else (u[-lg:], v)
        n = min(len(p), len(q))
        if n < 40: continue
        bb = max(bb, float(np.corrcoef(p[:n], q[:n])[0, 1]))
    sim.append(bb)
sim = np.array(sim)
print(f"  hasard : median {np.median(sim):.2f}, 95e {np.percentile(sim,95):.2f}, "
      f"max {sim.max():.2f}")
print(f"  -> {'ACCORD REEL' if r_ab > np.percentile(sim,99) else 'pas significatif'}")

# ---------- 2. serie moyenne ----------
if lag >= 0: ia, ib = np.arange(len(wA)), np.arange(lag, lag+len(wA))
else: ia, ib = np.arange(-lag, -lag+len(wB)), np.arange(len(wB))
ia = ia[(ia < len(wA))]; ib = ib[(ib < len(wB))]
n = min(len(ia), len(ib)); ia, ib = ia[:n], ib[:n]
wM = 0.5*(wA[ia]+wB[ib])
print(f"\nserie moyenne : {len(wM)} largeurs, moyenne {wM.mean():.3f} mm")
# correlation de chaque rayon a la moyenne
print(f"  r(A, moyenne) = {np.corrcoef(bpi(wA[ia]), bpi(wM))[0,1]:.3f} | "
      f"r(B, moyenne) = {np.corrcoef(bpi(wB[ib]), bpi(wM))[0,1]:.3f}")

# ---------- 3. datation ----------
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
NY = Y1-Y0+1; NOMS = [s["name"] for s in S]; FILES = np.array([s["file"] for s in S])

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
    nn_ = len(x); m1 = nn_-1
    nb = np.zeros(NY); glm = np.zeros(NY); ns = np.zeros(NY); tmx = np.zeros(NY)
    for o in range(NY-nn_+1):
        M = MSK[o:o+nn_] & mx[:, None]
        cnt = M.sum(axis=0).astype(float); good = cnt >= MINOV
        if good.sum() < 3: continue
        Y = IDX0[o:o+nn_]*M; Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
        num = cnt*sxy - sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)*np.maximum(cnt*syy-sy_**2, 1e-12))
        r_ = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r_*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r_*r_)
        G = MSG[o:o+m1]
        eg = (SGN0[o:o+m1] == sx[:, None]); tie = (SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*G
        tot = G.sum(axis=0)
        glk = np.where(tot > 25, 100.0*acc.sum(axis=0)/np.maximum(tot, 1), 50.)
        hit = good & (t >= TS)
        nb[o] = hit.sum(); ns[o] = good.sum(); tmx[o] = t[good].max()
        glm[o] = glk[hit].mean() if hit.any() else glk[good].mean()
    return nb, ns, glm, tmx

print(f"\n=== DATATION ===")
print(f"{'serie':<14}{'n':>5}{'nb':>5}{'nser':>6}{'GLK':>7}{'t max':>7}"
      f"{'debut':>7}{'fin':>7}")
OUT = {}
for nom, w, dec in (("rayon A", wA, 0), ("rayon B", wB, 0), ("MOYENNE", wM, ia[0])):
    nb, ns, glm, tmx = balayage(w)
    sc = nb + glm/1000.
    b = int(np.argmax(sc))
    OUT[nom] = dict(nb=int(nb[b]), ns=int(ns[b]), glk=float(glm[b]),
                    tmx=float(tmx[b]), debut=int(Y0+b-dec), fin=int(Y0+b+len(w)-dec),
                    scv=nb+glm/1000.)
    o = OUT[nom]
    print(f"{nom:<14}{len(w)+1:>5}{o['nb']:>5}{o['ns']:>6}{o['glk']:>7.1f}"
          f"{o['tmx']:>7.2f}{o['debut']:>7}{o['fin']:>7}")

print(f"\nseuils de hasard...")
snb = []; sgl = []
for _ in range(80):
    w = np.exp(rng.normal(0, .45, len(wM)))*124
    nb, ns, glm, _ = balayage(w)
    b = int(np.argmax(nb+glm/1000.)); snb.append(nb[b]); sgl.append(glm[b])
S_NB = float(np.percentile(snb, 95)); S_GL = float(np.percentile(sgl, 95))
print(f"  nb 95e = {S_NB:.0f} | GLK 95e = {S_GL:.1f}")

m = OUT["MOYENNE"]
ok = m["nb"] > S_NB and m["glk"] > S_GL
print(f"\n=== RESULTAT (serie moyenne) ===")
print(f"  {m['debut']} - {m['fin']}   nb={m['nb']}/{m['ns']}  GLK={m['glk']:.1f}  "
      f"t max={m['tmx']:.2f}")
print(f"  -> {'DATE' if ok else 'sous les seuils'}")
acc = [OUT[k]["fin"] for k in OUT]
print(f"  fins proposees par A, B, moyenne : {acc}")
print(f"  ecart max entre les trois : {max(acc)-min(acc)} ans")

json.dump({k: {kk: vv for kk, vv in v.items() if kk != "scv"} for k, v in OUT.items()}
          | {"r_AB": float(r_ab), "lag": int(lag), "seuil_nb": S_NB,
             "seuil_glk": S_GL, "hasard_r95": float(np.percentile(sim, 95))},
          open(os.path.join(WORK, "deux_rayons.json"), "w"), indent=1)

fig, ax = plt.subplots(2, 1, figsize=(16, 8))
ax[0].plot(wA[ia], lw=1, label=f"rayon A ({len(wA)+1} cernes)")
ax[0].plot(wB[ib], lw=1, label=f"rayon B ({len(wB)+1} cernes)")
ax[0].plot(wM, lw=2, color="k", alpha=.6, label="moyenne")
ax[0].legend(); ax[0].grid(alpha=.3); ax[0].set_ylabel("largeur (mm)")
ax[0].set_title(f"Les deux rayons apparies â€” r = {r_ab:.3f} (decalage {lag:+d})",
                fontweight="bold")
yr = np.arange(Y0, Y0+len(m["scv"]))
ax[1].plot(yr, m["scv"], lw=.8, color="#3b6ea5")
ax[1].axhline(S_NB, color="#c1443c", ls="--", label=f"hasard 95 % ({S_NB:.0f})")
ax[1].plot(m["debut"], m["nb"], "o", color="#c1443c", ms=9)
ax[1].legend(); ax[1].grid(alpha=.3)
ax[1].set_xlabel("annee du 1er cerne"); ax[1].set_ylabel("concordances")
plt.tight_layout(); plt.savefig(os.path.join(DIAG, "deux_rayons.png"), dpi=110)
print("-> diagnostic/deux_rayons.png")

