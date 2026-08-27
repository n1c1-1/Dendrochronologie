"""Calibration : que vaut un score t donne ? + bornes optimiste/pessimiste."""
import os, glob, re, json
import numpy as np

D = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
rng = np.random.default_rng(2024)

def parse(p):
    txt = open(p, encoding="utf-8", errors="replace").read(); out=[]
    for b in re.split(r"(?m)^\.\s+", txt)[1:]:
        rec={"name":b.splitlines()[0].strip(),"file":os.path.basename(p)}
        for k in ("ESP","LON","ORI","AUB"):
            m=re.search(rf"(?m)^\s*{k}\s+(\S*)\s*$",b)
            if m: rec[k]=m.group(1)
        m=re.search(r"VALeur.*?\n(.*?);",b,re.S)
        if m: rec["vals"]=[int(x) for x in re.findall(r"-?\d+",m.group(1))]
        out.append(rec)
    return out

S=[]
for f in sorted(glob.glob(os.path.join(D,"*.txt"))): S+=parse(f)
S=[s for s in S if s.get("vals") and s.get("ESP")=="QU" and s.get("ORI")
   and len(s["vals"])==int(s.get("LON",-1)) and min(s["vals"])>0]
for s in S: s["ori"]=int(s["ORI"]); s["v"]=np.array(s["vals"],float)
Y0=min(s["ori"] for s in S); Y1=max(s["ori"]+len(s["v"])-1 for s in S)
NY=Y1-Y0+1; YEARS=np.arange(Y0,Y1+1); FILES=sorted(set(s["file"] for s in S))

def bp(v,w=5):
    if len(v)<w+2: return None
    mm=np.convolve(v,np.ones(w)/w,mode="same")
    for i in range(w//2):
        mm[i]=v[:i+w//2+1].mean(); mm[-(i+1)]=v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm,1e-3,None))

for s in S: s["bp"]=bp(s["v"])
S=[s for s in S if s["bp"] is not None]
M=np.full((NY,len(S)),np.nan)
for j,s in enumerate(S): M[s["ori"]-Y0:s["ori"]-Y0+len(s["bp"]),j]=s["bp"]

def build(excl_idx=None, excl_file=None):
    keep=[k for k,o in enumerate(S)
          if (excl_file is None or o["file"]!=excl_file) and (excl_idx is None or k!=excl_idx)]
    with np.errstate(invalid="ignore"):
        mu=np.nanmean(M[:,keep],axis=1)
    mu[np.isfinite(M[:,keep]).sum(axis=1)<3]=np.nan
    return mu

M_LOBO={f:build(excl_file=f) for f in FILES}

def tval(x,y):
    m=np.isfinite(x)&np.isfinite(y); n=m.sum()
    if n<30: return np.nan
    a,b=x[m],y[m]
    if a.std()<1e-9 or b.std()<1e-9: return np.nan
    r=np.clip(np.corrcoef(a,b)[0,1],-0.999999,0.999999)
    return r*np.sqrt(n-2)/np.sqrt(1-r*r)

def slide(x,master,minov):
    n=len(x); ts=np.full(NY,np.nan)
    for o in range(NY-n+1):
        seg=master[o:o+n]
        if np.isfinite(seg).sum()<minov: continue
        ts[o]=tval(x,seg)
    return ts

def noisy(v,sig,nr):
    acc=np.zeros(len(v))
    for _ in range(nr): acc+=v*np.exp(rng.normal(0,sig,len(v)))
    return acc/nr

# ---------- collecte des essais ----------
N=65; SIG=0.12; NR=3
trials=[]
for j,s in enumerate(S):
    v=s["v"]
    if len(v)<N: continue
    sub=v[-N:]; true=s["ori"]+len(v)-N
    x=bp(noisy(sub,SIG,NR))
    for mode,master in (("LOBO",M_LOBO[s["file"]]),("LOSO",build(excl_idx=j))):
        ts=slide(x,master,int(0.9*N))
        if np.all(np.isnan(ts)): continue
        best=int(np.nanargmax(ts)); tb=ts[best]
        mk=np.ones(NY,bool); mk[max(0,best-5):best+6]=False
        t2=np.nanmax(np.where(mk,ts,np.nan))
        trials.append({"mode":mode,"t":float(tb),"marge":float(tb-t2),
                       "ok":bool(Y0+best==true),"fin":int(true+N-1)})

print(f"essais: {len(trials)}  (N={N}, sigma={SIG:.0%}, {NR} rayons moyennes)\n")

print("=== BORNES ===")
for mode in ("LOBO","LOSO"):
    T=[t for t in trials if t["mode"]==mode]
    good=[t for t in T if t["ok"] and t["t"]>=5 and t["marge"]>=1]
    lbl={"LOBO":"batiment exclu du referentiel (= cas reel, prudent)",
         "LOSO":"une seule serie exclue (= borne optimiste)"}[mode]
    print(f"  {mode}  {100*len(good)/len(T):>5.0f}%   {lbl}")

print("\n=== CALIBRATION : que vaut un score t ? (mode LOBO) ===")
print("Si votre meilleur pic donne ce t, quelle est la probabilite qu'il")
print("soit la BONNE annee ?\n")
T=[t for t in trials if t["mode"]=="LOBO"]
BINS=[(0,4),(4,5),(5,6),(6,7),(7,8),(8,10),(10,99)]
print(f"{'t du meilleur pic':<20}{'n':>6}{'P(correct)':>12}   avec marge>=2")
for lo,hi in BINS:
    sub=[x for x in T if lo<=x["t"]<hi]
    if not sub: continue
    p=100*sum(x["ok"] for x in sub)/len(sub)
    sub2=[x for x in sub if x["marge"]>=2]
    p2=(100*sum(x["ok"] for x in sub2)/len(sub2)) if sub2 else float("nan")
    n2=f"{p2:.0f}% (n={len(sub2)})" if sub2 else "-"
    print(f"{'t = '+str(lo)+' a '+str(hi):<20}{len(sub):>6}{p:>11.0f}%   {n2}")

print("\n=== EFFET DE LA MARGE SUR LE 2e CANDIDAT ===")
for lo,hi in [(0,1),(1,2),(2,3),(3,99)]:
    sub=[x for x in T if lo<=x["marge"]<hi and x["t"]>=5]
    if sub:
        print(f"  t>=5 et marge {lo}-{hi}: n={len(sub):>4}  P(correct)={100*sum(x['ok'] for x in sub)/len(sub):>3.0f}%")

print("\n=== 4. SI LA POUTRE EST RECENTE ? ===")
depth=np.isfinite(M).sum(axis=1)
for a,b in [(1500,1550),(1550,1600),(1600,1650),(1650,1700),(1700,1750),
            (1750,1800),(1800,1850),(1850,1894)]:
    m=(YEARS>=a)&(YEARS<b)
    print(f"  {a}-{b-1}: profondeur moy {depth[m].mean():>5.1f} series, max {depth[m].max():>3d}")
print(f"  apres 1893 : 0 serie  -> AUCUNE couverture")

json.dump(trials, open(os.path.join(os.path.dirname(D),"trials.json"),"w"))
print("\n-> trials.json")
