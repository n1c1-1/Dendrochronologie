"""Test correct : correlation entre rayons EN AUTORISANT UN DECALAGE.

Si deux rayons mesurent le meme arbre mais que l'un a rate 3 cernes,
leur correlation a decalage nul est nulle alors que le signal est bon.
Il faut chercher le meilleur decalage, comme on le fait pour le cross-dating.
"""
import os, json, itertools
import numpy as np

PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(PROJ, "travail", "series.json")))

def bp(v, w=5):
    v = np.asarray(v, float)
    mm = np.convolve(v, np.ones(w)/w, mode="same")
    for i in range(w//2):
        mm[i] = v[:i+w//2+1].mean(); mm[-(i+1)] = v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm, 1e-3, None))

def tval(r, n):
    r = np.clip(r, -0.999999, 0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

names = list(S)
B = {k: bp(S[k]["widths"]) for k in names}
for k in names:
    print(f"  {k}: {len(B[k])} largeurs, angle {S[k]['angle']:.0f} deg")

MAXLAG = 20
MINOV  = 28
print(f"\n=== correlation par paire, decalage libre (+/-{MAXLAG}) ===")
print(f"{'paire':<10}{'lag':>5}{'n':>5}{'r':>7}{'t':>7}   (lag>0 : le 2e a des cernes en plus au debut)")
best_pairs = []
for a, b in itertools.combinations(names, 2):
    x, y = B[a], B[b]
    bestr, bestlag, bestn = -2, 0, 0
    for lag in range(-MAXLAG, MAXLAG+1):
        if lag >= 0: xi, yi = x[:len(x)], y[lag:]
        else:        xi, yi = x[-lag:], y
        n = min(len(xi), len(yi))
        if n < MINOV: continue
        xi, yi = xi[:n], yi[:n]
        if xi.std() < 1e-9 or yi.std() < 1e-9: continue
        r = float(np.corrcoef(xi, yi)[0, 1])
        if r > bestr: bestr, bestlag, bestn = r, lag, n
    best_pairs.append((bestr, a, b, bestlag, bestn))
    print(f"{a}-{b:<6}{bestlag:>5}{bestn:>5}{bestr:>7.2f}{tval(bestr,bestn):>7.2f}")

best_pairs.sort(reverse=True)
print(f"\nmeilleure paire : {best_pairs[0][1]}-{best_pairs[0][2]} "
      f"r={best_pairs[0][0]:.2f} t={tval(best_pairs[0][0], best_pairs[0][4]):.2f} "
      f"au decalage {best_pairs[0][3]}")

# ---- niveau attendu par pur hasard, meme protocole ----
rng = np.random.default_rng(11)
sim = []
for _ in range(500):
    n1 = len(B[names[0]]); n2 = len(B[names[1]])
    x = bp(np.exp(rng.normal(0, .4, n1))*100)
    y = bp(np.exp(rng.normal(0, .4, n2))*100)
    br = -2
    for lag in range(-MAXLAG, MAXLAG+1):
        if lag >= 0: xi, yi = x, y[lag:]
        else:        xi, yi = x[-lag:], y
        n = min(len(xi), len(yi))
        if n < MINOV: continue
        r = float(np.corrcoef(xi[:n], yi[:n])[0, 1])
        br = max(br, r)
    sim.append(br)
sim = np.array(sim)
print(f"\n=== reference : deux series ALEATOIRES, meme recherche de decalage ===")
print(f"  r max median {np.median(sim):.2f}  |  90e centile {np.percentile(sim,90):.2f}"
      f"  |  99e {np.percentile(sim,99):.2f}  |  max {sim.max():.2f}")

obs = np.array([p[0] for p in best_pairs])
print(f"\n  mes 15 paires : median {np.median(obs):.2f}, max {obs.max():.2f}")
print(f"  paires au-dessus du 90e centile du hasard : "
      f"{(obs > np.percentile(sim,90)).sum()}/15")
print(f"  paires au-dessus du 99e centile du hasard : "
      f"{(obs > np.percentile(sim,99)).sum()}/15")
