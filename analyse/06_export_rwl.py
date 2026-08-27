"""Export Tucson/RWL correct : identifiants uniques garantis."""
import os, glob, re
import numpy as np

D = os.environ.get("DENDRO_CORPUS") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "referentiel", "46DENDRO")
OUTD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "referentiel_lot")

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

# identifiants : 4 lettres de site + numero sur 4 chiffres = 8 caracteres
seen=set(); ids=[]
for k,s in enumerate(S):
    base=re.sub(r"[^A-Za-z0-9]","",s["name"])[:4].upper().ljust(4,"X")
    sid=f"{base}{k+1:04d}"
    assert len(sid)==8 and sid not in seen
    seen.add(sid); ids.append(sid)

path=os.path.join(OUTD,"lot46_QU.rwl")
with open(path,"w",encoding="ascii",errors="replace",newline="\n") as f:
    for sid,s in zip(ids,S):
        y=int(s["ORI"]); v=[int(x) for x in s["vals"]]; i=0
        while i<len(v):
            dec=(y+i)//10*10; row=[]
            while i<len(v) and (y+i)//10*10==dec:
                row.append(v[i]); i+=1
            line=f"{sid:<8}{dec:>4}"+"".join(f"{x:>6}" for x in row)
            if i>=len(v) and len(row)<10:            # marqueur de fin sur la meme ligne
                line+=f"{999:>6}"; f.write(line+"\n")
            elif i>=len(v):                          # ligne pleine -> 999 sur la suivante
                f.write(line+"\n")
                f.write(f"{sid:<8}{dec+10:>4}{999:>6}\n")
            else:
                f.write(line+"\n")

# verification par relecture
lines=open(path,encoding="ascii").read().splitlines()
uid=sorted({l[:8] for l in lines})
print(f"series exportees : {len(S)}   identifiants uniques : {len(uid)}   lignes : {len(lines)}")

# relecture complete facon dplR et comparaison au corpus source
rec={}
for l in lines:
    sid=l[:8].strip(); dec=int(l[8:12])
    vals=[int(l[j:j+6]) for j in range(12,len(l),6) if l[j:j+6].strip()]
    rec.setdefault(sid,[]).append((dec,vals))
errs=0
for sid,s in zip(ids,S):
    ch=rec[sid]; first_dec,first_vals=ch[0]
    start=first_dec+10-len(first_vals) if len(first_vals)<10 else first_dec
    flat=[x for _,vs in ch for x in vs]
    if flat and flat[-1]==999: flat=flat[:-1]
    ok = (start==int(s["ORI"])) and (flat==[int(x) for x in s["vals"]])
    if not ok:
        errs+=1
        if errs<=3: print("  ECART:",sid,start,int(s["ORI"]),len(flat),len(s["vals"]))
print(f"relecture : {len(S)-errs}/{len(S)} series identiques a la source"
      f"  -> {'OK' if errs==0 else str(errs)+' ERREURS'}")
