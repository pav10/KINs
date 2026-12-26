import json, sys, time
from cert import *
from math import gcd
import cypari2
recs=[]
for fn in ("s2.jsonl","s3.jsonl"):
    for L in open(__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "data", "r14", {"s2.jsonl":"unimodular_s2.jsonl","s3.jsonl":"unimodular_s3.jsonl"}.get(fn, fn))):
        R=json.loads(L)
        if R['classes']==2*R['s']: recs.append(R)
seen=set()
for R in recs:
    key=(R['a'],R['i'],R['U'],R['r'],R['t'])
    if key in seen: continue
    seen.add(key)
    a,i,U,r,t=key
    m={1:3,3:5,5:7,2:4,4:6}.get(i)
    from math import isqrt
    m=isqrt(1+i*(a-i)); assert m*m==1+i*(a-i)
    P=[U]+[a]*(2*r+1)+[U]
    K,(h,g,_,h2)=field_of(P,t)
    d=K.Dy if t%2 else K.Dy//4
    t1=time.time()
    # skip factoring here; squarefree via pari (BPSW) for big d
    sq = bool(pari.issquarefree(d)) if d.bit_length()>110 else all(e==1 for e in factorint(d).values())
    per=cf_omega(d)
    B=betas(K,P,len(P)+3)
    X=[[i,m],[m,a-i]]
    G=[[K.add(B[1],K.sc(X[0][0],B[2])),K.sc(X[0][1],B[2])],[K.sc(X[0][1],B[2]),K.add(B[1],K.sc(X[1][1],B[2]))]]
    ncl,pe,vals=s_sq(K,P,G,d)
    print(dict(s=2*r+4,a=a,U=U,digits=len(str(d)),sqfree=sq,mod4=d%4,per_ok=(per==P+[t]),classes=ncl,hit=sum(1 for x in pe if x),sec=round(time.time()-t1,1)),flush=True)
