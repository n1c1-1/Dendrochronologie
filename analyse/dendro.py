# -*- coding: utf-8 -*-
"""Noyau de datation dendrochronologique.

Tout ce qui touche au referentiel et au calage vit ici, et nulle part
ailleurs. Les scripts d'analyse et le GUI importent ce module.

Pourquoi : la meme trentaine de lignes (lecture du corpus, indices, balayage)
etait recopiee dans une dizaine de scripts. C'est ainsi qu'une formule d'annee
fausse a pu survivre dans certains et pas dans d'autres.

    from dendro import charger_corpus, dater, matchs
    C = charger_corpus()
    d = dater(C, largeurs_mm)
    print(d["annee"], d["nb"], d["t_max"])

Le referentiel n'est pas distribue avec le code. Il est cherche dans l'ordre :
  1. la variable d'environnement DENDRO_CORPUS
  2. <projet>/referentiel/46DENDRO
  3. sinon une erreur explicite
"""
import os, re, glob, json, hashlib
import numpy as np

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# reglages de reference, valides sur la poutre 3 puis la poutre 4
TS = 3.5              # seuil du t de Baillie-Pilcher pour compter une concordance
MINOV = 45            # recouvrement minimal, en annees (a abaisser si serie courte)
MIN_SIGNES = 20       # nombre minimal de signes pour que la GLK ait un sens
MIN_COUVRANTES = 5    # nombre minimal de series couvrantes pour scorer un calage

# A INCREMENTER des que lire_fichier change : sinon le cache continue de
# servir des donnees lues par l'ancienne version du lecteur. C'est arrive.
VERSION_PARSEUR = 2


# ===================================================================
#  ou est le corpus
# ===================================================================
def dossier_corpus(chemin=None):
    """rend le dossier du referentiel, ou leve une erreur qui explique"""
    for c in (chemin, os.environ.get("DENDRO_CORPUS"),
              os.path.join(RACINE, "referentiel", "46DENDRO")):
        if c and os.path.isdir(c) and glob.glob(os.path.join(c, "*.txt")):
            return c
    raise RuntimeError(
        "referentiel introuvable.\n"
        "Il devrait se trouver dans  " +
        os.path.join(RACINE, "referentiel", "46DENDRO") + "\n"
        "S'il a ete deplace, pointez la variable d'environnement "
        "DENDRO_CORPUS vers son dossier.\n"
        "Un corpus synthetique est aussi fourni : analyse/corpus_test/")


# ===================================================================
#  lecture
# ===================================================================
def lire_fichier(p):
    """un fichier .txt du corpus -> liste de series brutes"""
    txt = open(p, encoding="utf-8", errors="replace").read()
    out = []
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec = {"file": os.path.basename(p), "name": b.splitlines()[0].strip()}
        for k in ("ESP", "LON", "ORI", "TER", "AUB"):
            m = re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$", b)
            if m: rec[k] = m.group(1)
        m = re.search(r"VALeur.*?\n(.*?);", b, re.S)
        if m: rec["vals"] = [int(x) for x in re.findall(r"-?\d+", m.group(1))]
        out.append(rec)
    return out


def diflog(v):
    """indice retenu : difference premiere du logarithme des largeurs.
    Le premier terme est NaN, il n'a pas de predecesseur."""
    lv = np.log(np.clip(np.asarray(v, float), 1e-3, None))
    return np.concatenate([[np.nan], np.diff(lv)])


class Corpus:
    """le referentiel, pret pour le balayage"""

    def __init__(self, series, dossier):
        self.series = series
        self.dossier = dossier
        self.noms = [s["name"] for s in series]
        self.fichiers = np.array([s["file"] for s in series])
        self.Y0 = min(int(s["ORI"]) for s in series)
        self.Y1 = max(int(s["ORI"])+len(s["vals"])-1 for s in series)
        self.NY = self.Y1-self.Y0+1
        n = len(series)
        self.IDX = np.full((self.NY, n), np.nan)
        self.SGN = np.full((self.NY, n), np.nan)
        for j, s in enumerate(series):
            a = int(s["ORI"])-self.Y0
            v = np.asarray(s["vals"], float)
            self.IDX[a:a+len(v), j] = diflog(v)
            d = np.sign(np.diff(v))
            self.SGN[a:a+len(d), j] = d
        self.MSK = np.isfinite(self.IDX); self.IDX0 = np.nan_to_num(self.IDX)
        self.MSG = np.isfinite(self.SGN); self.SGN0 = np.nan_to_num(self.SGN)
        self.profondeur = self.MSK.sum(axis=1)     # series couvrantes par annee

    def __len__(self): return len(self.series)

    def __repr__(self):
        return (f"<Corpus {len(self.series)} series {self.Y0}-{self.Y1} "
                f"({os.path.basename(self.dossier)})>")

    def annee(self, i): return self.Y0+i
    def periode(self, j):
        s = self.series[j]
        return int(s["ORI"]), int(s["ORI"])+len(s["vals"])-1


def charger_corpus(chemin=None, espece="QU", cache=True, silencieux=False):
    """lit le referentiel et prepare les matrices. Le resultat est mis en
    cache : la relecture des 27 fichiers prend 3 s, le cache 30 ms."""
    d = dossier_corpus(chemin)
    fichiers = sorted(glob.glob(os.path.join(d, "*.txt")))
    sig = hashlib.md5(
        ("|".join(f"{os.path.basename(f)}:{os.path.getmtime(f):.0f}:"
                  f"{os.path.getsize(f)}" for f in fichiers)
         + f"|{espece}|v{VERSION_PARSEUR}").encode()).hexdigest()[:12]
    pc = os.path.join(d, f".cache_{sig}.json")
    if cache and os.path.exists(pc):
        try:
            S = json.load(open(pc, encoding="utf-8"))
            if not silencieux: print(f"corpus (cache) : {len(S)} series")
            return Corpus(S, d)
        except Exception:
            pass
    S = []
    for f in fichiers: S += lire_fichier(f)
    S = [s for s in S
         if s.get("vals") and s.get("ORI")
         and (espece is None or s.get("ESP") == espece)
         and len(s["vals"]) == int(s.get("LON", -1)) and min(s["vals"]) > 0]
    if not S:
        raise RuntimeError(f"aucune serie exploitable dans {d}")
    if cache:
        try: json.dump(S, open(pc, "w", encoding="utf-8"))
        except Exception: pass
    C = Corpus(S, d)
    if not silencieux: print(f"corpus : {C}")
    return C


# ===================================================================
#  calage
# ===================================================================
def annee_fin(o, L, Y0):
    """annee du DERNIER cerne d'une serie de L largeurs calee a l'offset o.

    Calee sur des morceaux de series du Lot dont les dates sont connues :
    c'est bien -1, et non +0 comme dans mes premiers scripts. Voir
    test_dendro.py, test_formule_annee.
    """
    return Y0+o+L-1


def _glissant(a, B, n, entier=False, demi=False):
    """somme glissante R[o, j] = somme_k a[k] * B[o+k, j], par FFT.

    entier / demi : la somme vaut un entier (un comptage) ou un multiple de
    0.5 (un accord de signes). On l'arrondit, sinon l'erreur de la FFT
    (~1e-12) peut faire basculer une comparaison a un seuil entier.
    """
    from scipy.signal import fftconvolve
    R = fftconvolve(B, np.asarray(a, float)[::-1, None], mode="valid", axes=0)
    if entier: R = np.rint(R)
    elif demi: R = np.rint(2.0*R)/2.0
    return R


def _balayage_fft(C, w, minov, ts, exclure, min_couvrantes):
    """meme calcul que la boucle, mais tous les calages d'un coup.

    Les six sommes de la correlation et les trois de la Gleichlaufigkeit
    sont des sommes glissantes. Pour la GLK, on separe les signes de la
    reference en trois matrices (hausse, baisse, egalite), ce qui rend
    l'accord lineaire donc glissable.
    """
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    NO = C.NY-n+1
    un = mx.astype(float)
    MSKf = C.MSK.astype(float)

    cnt = _glissant(un, MSKf, n, entier=True)
    Sx = _glissant(x0, MSKf, n)
    Sxx = _glissant(x0*x0, MSKf, n)
    Sy = _glissant(un, C.IDX0, n)
    Syy = _glissant(un, C.IDX0*C.IDX0, n)
    Sxy = _glissant(x0, C.IDX0, n)
    if exclure is not None: cnt[:, exclure] = 0.0

    good = cnt >= minov
    assez = good.sum(axis=1) >= 3
    num = cnt*Sxy-Sx*Sy
    den = np.sqrt(np.maximum(cnt*Sxx-Sx**2, 1e-12)
                  * np.maximum(cnt*Syy-Sy**2, 1e-12))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)

    P = ((C.SGN0 == 1) & C.MSG).astype(float)
    N = ((C.SGN0 == -1) & C.MSG).astype(float)
    Z = ((C.SGN0 == 0) & C.MSG).astype(float)
    aP = np.where(sx > 0, 1.0, np.where(sx < 0, 0.0, 0.5))
    aN = np.where(sx < 0, 1.0, np.where(sx > 0, 0.0, 0.5))
    un1 = np.ones(m1)
    acc = (_glissant(aP, P, m1, demi=True)+_glissant(aN, N, m1, demi=True)
           + 0.5*_glissant(un1, Z, m1, entier=True))[:NO]
    tot = _glissant(un1, P+N+Z, m1, entier=True)[:NO]
    if exclure is not None: acc[:, exclure] = 0.0; tot[:, exclure] = 0.0
    glk = np.where(tot > MIN_SIGNES, 100.0*acc/np.maximum(tot, 1), 50.0)

    hit = good & (t >= ts)
    nb = np.zeros(C.NY); ns = np.zeros(C.NY)
    glm = np.zeros(C.NY); tmx = np.zeros(C.NY)
    nb[:NO] = np.where(assez, hit.sum(axis=1), 0)
    ns[:NO] = np.where(assez, good.sum(axis=1), 0)
    tmx[:NO] = np.where(assez, np.max(np.where(good, t, -np.inf), axis=1), 0)
    nh = hit.sum(axis=1)
    sh = np.where(hit, glk, 0).sum(axis=1)
    sg = np.where(good, glk, 0).sum(axis=1)
    glm[:NO] = np.where(assez,
                        np.where(nh > 0, sh/np.maximum(nh, 1),
                                 sg/np.maximum(good.sum(axis=1), 1)), 0)
    return nb, ns, glm, tmx


def balayage(C, w, minov=MINOV, ts=TS, exclure=None, detail=False,
             min_couvrantes=MIN_COUVRANTES, rapide=True):
    """voir _balayage_boucle. rapide=False force la version de reference."""
    if rapide and not detail:
        nb, ns, glm, tmx = _balayage_fft(C, w, minov, ts, exclure,
                                         min_couvrantes)
        return {"nb": nb, "ns": ns, "glk": glm, "t_max": tmx,
                "score": score(nb, ns, glm, min_couvrantes),
                "n": len(w), "L": len(w)}
    return _balayage_boucle(C, w, minov, ts, exclure, detail, min_couvrantes)


def _balayage_boucle(C, w, minov=MINOV, ts=TS, exclure=None, detail=False,
                     min_couvrantes=MIN_COUVRANTES):
    """essaie tous les calages possibles de la serie w sur le corpus.

    w        largeurs de cernes, en mm (ou toute unite : diflog l'annule)
    minov    recouvrement minimal exige avec une serie de reference
    exclure  masque booleen des series a ignorer (validation croisee)
    detail   si vrai, rend aussi les matrices t et GLK completes

    Rend un dict de tableaux indexes par offset : nb (concordances), ns
    (series couvrantes), glk (moyenne des concordantes), t_max, score.

    Version de reference, gardee pour verifier _balayage_fft. Une premiere
    tentative de vectorisation par vues a pas glissant s'etait revelee plus
    lente que cette boucle ; c'est la voie par FFT qui gagne.
    """
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    NY = C.NY
    nb = np.zeros(NY); ns = np.zeros(NY)
    glm = np.zeros(NY); tmx = np.zeros(NY)
    T = np.full((NY, len(C)), np.nan) if detail else None
    G = np.full((NY, len(C)), np.nan) if detail else None
    for o in range(NY-n+1):
        M = C.MSK[o:o+n] & mx[:, None]
        if exclure is not None: M = M & ~exclure[None, :]
        cnt = M.sum(axis=0).astype(float)
        good = cnt >= minov
        if good.sum() < 3: continue
        Y = C.IDX0[o:o+n]*M; Xm = x0[:, None]*M
        sx_ = Xm.sum(0); sy_ = Y.sum(0)
        sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
        num = cnt*sxy-sx_*sy_
        den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)
                      * np.maximum(cnt*syy-sy_**2, 1e-12))
        r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
        t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
        Gm = C.MSG[o:o+m1]
        if exclure is not None: Gm = Gm & ~exclure[None, :]
        eg = (C.SGN0[o:o+m1] == sx[:, None])
        tie = (C.SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
        acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*Gm
        tot = Gm.sum(axis=0)
        glk = np.where(tot > MIN_SIGNES,
                       100.0*acc.sum(axis=0)/np.maximum(tot, 1), 50.0)
        hit = good & (t >= ts)
        nb[o] = hit.sum(); ns[o] = good.sum()
        tmx[o] = t[good].max() if good.any() else 0.0
        glm[o] = glk[hit].mean() if hit.any() else glk[good].mean()
        if detail:
            T[o] = np.where(good, t, np.nan); G[o] = np.where(good, glk, np.nan)
    out = {"nb": nb, "ns": ns, "glk": glm, "t_max": tmx,
           "score": score(nb, ns, glm, min_couvrantes), "n": n, "L": len(w)}
    if detail: out["T"] = T; out["GLK"] = G
    return out


def score(nb, ns, glk, min_couvrantes=MIN_COUVRANTES):
    """vraisemblance d'un calage : des concordances au-dela d'une seule,
    ponderees par la qualite du parallelisme. Un calage vu par trop peu de
    series de reference ne vaut rien."""
    return np.where(ns >= min_couvrantes,
                    np.maximum(nb-1.0, 0)*np.maximum(glk-55.0, 0)/10.0, 0.0)


def dater(C, w, minov=MINOV, ts=TS, exclure=None,
          min_couvrantes=MIN_COUVRANTES):
    """meilleur calage de la serie telle qu'elle est mesuree"""
    b = balayage(C, w, minov, ts, exclure, min_couvrantes=min_couvrantes)
    v = b["score"]
    if v.max() <= 0: return None
    o = int(np.argmax(v)); tri = np.sort(v)
    return {"offset": o, "annee": annee_fin(o, len(w), C.Y0),
            "debut": annee_fin(o, len(w), C.Y0)-len(w),
            "score": float(v[o]), "nb": float(b["nb"][o]),
            "ns": float(b["ns"][o]), "glk": float(b["glk"][o]),
            "t_max": float(b["t_max"][o]),
            "marge": float(v[o]-tri[-2]) if len(tri) > 1 else 0.0,
            "balayage": b}


def candidats(C, w, minov=MINOV, ts=TS, n=6, ecart=6):
    """les n meilleures annees, en ecartant les calages voisins"""
    b = balayage(C, w, minov, ts); v = b["score"]
    ordre = np.argsort(v)[::-1]
    out = []
    for o in ordre:
        if v[o] <= 0: break
        a = annee_fin(int(o), len(w), C.Y0)
        if any(abs(a-c["annee"]) <= ecart for c in out): continue
        out.append({"annee": a, "offset": int(o), "score": float(v[o]),
                    "nb": float(b["nb"][o]), "ns": float(b["ns"][o]),
                    "glk": float(b["glk"][o]), "t_max": float(b["t_max"][o])})
        if len(out) >= n: break
    return out


def matchs(C, w, annee, minov=MINOV, ts=TS, tous=False):
    """liste nominative des series de reference qui concordent a ce calage.

    C'est la sortie que reclame un dossier : pas un t agrege, mais quelles
    series, de quels sites, sur quelle periode.
    """
    o = annee-C.Y0-len(w)+1
    if not (0 <= o <= C.NY-len(w)):
        raise ValueError(f"annee {annee} hors du corpus {C.Y0}-{C.Y1}")
    x = diflog(w); mx = np.isfinite(x); x0 = np.nan_to_num(x)
    sx = np.sign(np.diff(np.asarray(w, float)))
    n = len(x); m1 = n-1
    M = C.MSK[o:o+n] & mx[:, None]
    cnt = M.sum(axis=0).astype(float)
    Y = C.IDX0[o:o+n]*M; Xm = x0[:, None]*M
    sx_ = Xm.sum(0); sy_ = Y.sum(0)
    sxx = (Xm*x0[:, None]).sum(0); syy = (Y*Y).sum(0); sxy = (Xm*Y).sum(0)
    num = cnt*sxy-sx_*sy_
    den = np.sqrt(np.maximum(cnt*sxx-sx_**2, 1e-12)
                  * np.maximum(cnt*syy-sy_**2, 1e-12))
    r = np.clip(np.where(den > 0, num/den, 0.), -.999999, .999999)
    t = r*np.sqrt(np.maximum(cnt-2, 1))/np.sqrt(1-r*r)
    Gm = C.MSG[o:o+m1]
    eg = (C.SGN0[o:o+m1] == sx[:, None])
    tie = (C.SGN0[o:o+m1] == 0) | (sx[:, None] == 0)
    acc = ((eg & ~tie).astype(float)+0.5*tie.astype(float))*Gm
    tot = Gm.sum(axis=0)
    glk = np.where(tot > MIN_SIGNES,
                   100.0*acc.sum(axis=0)/np.maximum(tot, 1), np.nan)
    out = []
    for j in range(len(C)):
        if cnt[j] < minov: continue
        if not tous and t[j] < ts: continue
        d, f = C.periode(j)
        out.append({"serie": C.noms[j], "fichier": C.fichiers[j],
                    "t": float(t[j]), "r": float(r[j]),
                    "glk": float(glk[j]) if np.isfinite(glk[j]) else None,
                    "recouvrement": int(cnt[j]), "debut": d, "fin": f,
                    "indice": j})
    out.sort(key=lambda d: -d["t"])
    return out


# ===================================================================
#  plusieurs rayons
# ===================================================================
def accord(a, b, lag_max=8, n_min=20):
    """decalage qui aligne le mieux deux rayons du meme arbre.

    Rend (r, decalage, n) avec la convention : indice dans a = indice dans b
    + decalage.
    """
    xa, xb = diflog(a), diflog(b)
    best = (-9.0, 0, 0)
    for lag in range(-lag_max, lag_max+1):
        i0, j0 = max(0, lag), max(0, -lag)
        n = min(len(xa)-i0, len(xb)-j0)
        if n < n_min: continue
        u, v = xa[i0:i0+n], xb[j0:j0+n]
        m = np.isfinite(u) & np.isfinite(v)
        if m.sum() < n_min: continue
        rr = float(np.corrcoef(u[m], v[m])[0, 1])
        if rr > best[0]: best = (rr, lag, int(m.sum()))
    return best


def seuil_hasard(n, p=0.05):
    """correlation au-dela de laquelle r n'est plus du bruit, a p pres"""
    return 1.96/np.sqrt(max(n-3, 1)) if p == 0.05 else 2.58/np.sqrt(max(n-3, 1))


def serie_moyenne(rayons):
    """moyenne de plusieurs rayons du meme arbre, apres alignement.

    rayons : liste de tableaux de largeurs (mm). Le plus long sert de
    reference. Chaque rayon est ramene au meme niveau moyen avant moyennage,
    sinon un rayon a croissance forte ecraserait les autres.

    Rend (largeurs_moyennes, infos) ; infos contient les decalages, les
    correlations, et le nombre de rayons par position.
    """
    base = int(np.argmax([len(w) for w in rayons]))
    L = len(rayons[base])
    gm = np.exp(np.mean([np.log(w).mean() for w in rayons]))
    acc = np.zeros(L); cnt = np.zeros(L); infos = []
    for k, w in enumerate(rayons):
        wk = np.asarray(w, float)*(gm/np.exp(np.log(w).mean()))
        if k == base:
            lag, r, nn = 0, 1.0, len(wk)
        else:
            r, lag, nn = accord(rayons[base], w)
        infos.append({"rayon": k, "decalage": lag, "r": r, "n": nn,
                      "base": k == base})
        for i in range(len(wk)):
            p = i+lag
            if 0 <= p < L: acc[p] += wk[i]; cnt[p] += 1
    ok = cnt > 0
    return acc[ok]/cnt[ok], {"base": base, "rayons": infos,
                             "n_par_position": cnt[ok].astype(int)}


def coherence_decalages(rayons, infos=None):
    """les decalages entre rayons doivent se refermer : si A->B vaut 6 et
    A->C vaut 2, alors B->C doit valoir -4. Un triangle qui ne se referme
    pas signale une erreur de comptage."""
    n = len(rayons); lags = {}
    for i in range(n):
        for j in range(i+1, n):
            r, lag, nn = accord(rayons[i], rayons[j])
            lags[(i, j)] = {"r": r, "decalage": lag, "n": nn,
                            "seuil": seuil_hasard(nn),
                            "significatif": r > seuil_hasard(nn)}
    ecarts = []
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                attendu = lags[(i, k)]["decalage"]-lags[(i, j)]["decalage"]
                ecarts.append({"triangle": (i, j, k), "attendu": attendu,
                               "mesure": lags[(j, k)]["decalage"],
                               "ecart": lags[(j, k)]["decalage"]-attendu})
    return lags, ecarts


# ===================================================================
#  test de hasard
# ===================================================================
def substituts(w, n=200, graine=0):
    """series de substitution : meme spectre, donc meme allure de croissance,
    mais phases aleatoires -> aucun calage vrai ne peut subsister."""
    rng = np.random.default_rng(graine)
    x = diflog(w); x = x[np.isfinite(x)]
    F = np.fft.rfft(x-x.mean()); amp = np.abs(F)
    w = np.asarray(w, float)
    for _ in range(n):
        ph = rng.uniform(0, 2*np.pi, len(F)); ph[0] = 0
        y = np.fft.irfft(amp*np.exp(1j*ph), n=len(x))
        lw = np.concatenate([[np.log(w[0])], np.log(w[0])+np.cumsum(y)])
        yield np.clip(np.exp(lw-lw.mean()+np.log(w).mean()), 0.2, 20.0)


def test_hasard(C, w, minov=MINOV, ts=TS, n=200, graine=0, cible=None,
                progression=None):
    """quelle part du hasard fait aussi bien ? Rend p_score et, si une annee
    cible est donnee, la part des substituts qui tombent a +/-2 ans."""
    d0 = dater(C, w, minov, ts)
    if d0 is None: return None
    sc = []; an = []
    for i, ws in enumerate(substituts(w, n, graine)):
        d = dater(C, ws, minov, ts)
        if d: sc.append(d["score"]); an.append(d["annee"])
        if progression and not progression(i+1, n): break
    sc = np.array(sc); an = np.array(an)
    out = {"annee": d0["annee"], "score": d0["score"], "n_substituts": len(sc),
           "p_score": float((sc >= d0["score"]).mean()) if len(sc) else None,
           "scores": sc, "annees": an}
    if cible is not None and len(an):
        out["p_annee"] = float((np.abs(an-cible) <= 2).mean())
        out["hasard_uniforme"] = 5.0/max(C.NY-len(w), 1)
    return out


# ===================================================================
#  lecture des mesures du GUI
# ===================================================================
def charger_projet(chemin):
    """un projet enregistre par le GUI -> largeurs en mm et metadonnees"""
    d = json.load(open(chemin, encoding="utf-8"))
    pos = np.array(d["positions_cm"], float)
    return {"nom": d["nom"], "jeu": d.get("jeu"), "positions_cm": pos,
            "largeurs_mm": np.diff(pos)*10,
            "douteux": np.array(d.get("douteux", [False]*len(pos)), bool),
            "fin_bois_cm": d.get("fin_bois_cm"), "date": d.get("date"),
            "chemin": chemin}


def projets_du_jeu(dossier_jeu):
    return sorted(glob.glob(os.path.join(dossier_jeu, "projets", "*.json")))


def aubier(annee_dernier_cerne, cernes_manquants=0):
    """abattage estime a partir du dernier cerne mesure.
    Chene francais : 4 a 34 cernes d'aubier, mediane 15."""
    a = annee_dernier_cerne+cernes_manquants
    return {"dernier_cerne_present": a, "min": a+4, "max": a+34,
            "probable": a+15}


if __name__ == "__main__":
    C = charger_corpus()
    print(C)
    print(f"   profondeur : mediane {np.median(C.profondeur):.0f} series, "
          f"maxi {C.profondeur.max()} en {C.Y0+int(np.argmax(C.profondeur))}")
