"""Figure de synthese + export du referentiel maitre (chronologie moyenne)."""
import os, glob, re, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
PROJ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTD = os.path.join(PROJ, "referentiel_lot"); os.makedirs(OUTD, exist_ok=True)
DIAG = os.path.join(PROJ, "diagnostic"); os.makedirs(DIAG, exist_ok=True)

def parse(p):
    txt=open(p,encoding="utf-8",errors="replace").read(); out=[]
    for b in re.split(r"(?m)^\.\s+",txt)[1:]:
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
YEARS=np.arange(Y0,Y1+1); NY=len(YEARS)

def bp(v,w=5):
    mm=np.convolve(v,np.ones(w)/w,mode="same")
    for i in range(w//2):
        mm[i]=v[:i+w//2+1].mean(); mm[-(i+1)]=v[-(i+w//2+1):].mean()
    return np.log(np.clip(100.0*v/mm,1e-3,None))

M=np.full((NY,len(S)),np.nan); RAW=np.full((NY,len(S)),np.nan)
for j,s in enumerate(S):
    a=s["ori"]-Y0
    M[a:a+len(s["v"]),j]=bp(s["v"]); RAW[a:a+len(s["v"]),j]=s["v"]
with np.errstate(invalid="ignore"):
    master=np.nanmean(M,axis=1); rawmean=np.nanmean(RAW,axis=1)
depth=np.isfinite(M).sum(axis=1)

# ---- export referentiel ----
with open(os.path.join(OUTD,"master_lot_QU.csv"),"w",encoding="utf-8") as f:
    f.write("annee,indice_BP_log,largeur_moy_centieme_mm,profondeur_series\n")
    for i,y in enumerate(YEARS):
        if depth[i]==0: continue
        f.write(f"{y},{master[i]:.5f},{rawmean[i]:.1f},{depth[i]}\n")

# ---- export Tucson RWL (lisible par dplPy / CDendro / COFECHA) ----
def tucson_id(s,k):
    base=re.sub(r"[^A-Za-z0-9]","",s["name"])[:6].upper().ljust(6,"X")
    return f"{base}{k:02d}"[:8]
with open(os.path.join(OUTD,"lot46_QU.rwl"),"w",encoding="ascii",errors="replace") as f:
    for k,s in enumerate(S):
        sid=tucson_id(s,k); y=s["ori"]; v=list(s["v"])
        i=0
        while i<len(v):
            dec=(y+i)//10*10
            row=[];
            while i<len(v) and (y+i)//10*10==dec:
                row.append(v[i]); i+=1
            f.write(f"{sid:<8}{dec:>4}"+"".join(f"{int(x):>6}" for x in row))
            if i>=len(v): f.write(f"{999:>6}")
            f.write("\n")
print(f"referentiel exporte : {len(S)} series -> referentiel_lot/")

# ---- figure ----
trials=json.load(open(os.path.join(os.path.dirname(D),"trials.json")))
T=[t for t in trials if t["mode"]=="LOBO"]

fig=plt.figure(figsize=(15,9))
gs=fig.add_gridspec(3,2,height_ratios=[1.5,1,1],hspace=0.45,wspace=0.22)

ax=fig.add_subplot(gs[0,:])
ax.fill_between(YEARS,0,depth,color="#3b6ea5",alpha=.85,lw=0)
ax.set_title("Profondeur du referentiel 46DENDRO (nb de series de chene par annee)",fontweight="bold")
ax.set_xlabel("annee"); ax.set_ylabel("nb de series"); ax.set_xlim(Y0,Y1)
for a,b,lab in [(1550,1600,"TROU\n1550-1600"),(1750,1800,"TROU\n1750-1800")]:
    ax.axvspan(a,b,color="#c1443c",alpha=.28,lw=0)
    ax.text((a+b)/2,ax.get_ylim()[1]*.72,lab,ha="center",color="#8c2f28",
            fontweight="bold",fontsize=9)
ax.axvspan(1893,Y1+30,color="#c1443c",alpha=.28,lw=0)
ax.text(1893,ax.get_ylim()[1]*.45,"  aucune donnee\n  apres 1893",color="#8c2f28",
        fontweight="bold",fontsize=9,va="center")
ax.axhline(10,ls="--",lw=1,color="k"); ax.text(Y0+8,12,"seuil de confort (10 series)",fontsize=8)

ax=fig.add_subplot(gs[1,0])
BINS=[(0,4),(4,5),(5,6),(6,7),(7,99)]; xs=[];ys=[];ns=[]
for lo,hi in BINS:
    sub=[x for x in T if lo<=x["t"]<hi]
    if sub: xs.append(f"{lo}-{hi if hi<99 else '+'}"); ys.append(100*sum(x["ok"] for x in sub)/len(sub)); ns.append(len(sub))
b=ax.bar(xs,ys,color=["#c1443c" if v<70 else "#4a8c5f" for v in ys])
for r,n in zip(b,ns): ax.text(r.get_x()+r.get_width()/2,r.get_height()+2,f"n={n}",ha="center",fontsize=8)
ax.set_ylim(0,112); ax.set_title("Fiabilite selon le score t obtenu",fontweight="bold")
ax.set_xlabel("t de Baillie-Pilcher du meilleur pic"); ax.set_ylabel("% de dates correctes")
ax.axhline(95,ls="--",lw=1,color="k")

ax=fig.add_subplot(gs[1,1])
PER=[(1050,1150),(1150,1250),(1250,1350),(1350,1450),(1450,1550),
     (1550,1650),(1650,1750),(1750,1850),(1850,1894)]
lab=[];val=[]
for a,b_ in PER:
    m=(YEARS>=a)&(YEARS<b_); lab.append(str(a)[:2]+"e"); val.append(depth[m].mean())
ax.bar(lab,val,color=["#4a8c5f" if v>=10 else "#e0a33a" if v>=3 else "#c1443c" for v in val])
ax.axhline(10,ls="--",lw=1,color="k")
ax.set_title("Profondeur moyenne par siecle",fontweight="bold"); ax.set_ylabel("nb series")

ax=fig.add_subplot(gs[2,:])
sc=[(0,"mesure parfaite",31),(1,"photo 1 rayon",14),(2,"photo 3 rayons\n(realiste)",26),
    (3,"photo 3 rayons\n+1 cerne manque",4)]
ax.barh([s[1] for s in sc],[s[2] for s in sc],
        color=["#7a7a7a","#e0a33a","#4a8c5f","#c1443c"])
for i,s in enumerate(sc): ax.text(s[2]+1,i,f"{s[2]}%",va="center",fontweight="bold")
ax.set_xlim(0,50); ax.set_xlabel("% de datations correctes (validation croisee, N=65 cernes)")
ax.set_title("Chances de datation selon la qualite de la mesure  —  "
             "une seule erreur de comptage detruit tout",fontweight="bold")
plt.savefig(os.path.join(DIAG,"chances_datation.png"),dpi=110,bbox_inches="tight")
print("-> diagnostic/chances_datation.png")
