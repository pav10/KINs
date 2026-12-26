from gen import *
import pickle
D,d,G=setup(30,29,0,707221,28); eps=d['eps']; m=28; u=eps*eps; ui=u.inv()
g1=G(5); g2=[[eps*x for x in row] for row in G(5)]
V1,V2=pickle.load(open('V12.pkl','rb'))
def canon(v):
    best=(v,0)
    for k in range(-6,7):
        w=v
        for _ in range(abs(k)): w=w*(u if k>0 else ui)
        if w.trace()<best[0].trace(): best=(w,k)
    return best
C1={};C2={}
for v in V1: c,k=canon(v); C1.setdefault(c,[]).append((v,k))
for v in V2: c,k=canon(v); C2.setdefault(c,[]).append((v,k))
best=0
for c in set(C1)&set(C2):
    for v1,k1 in C1[c]:
        for v2,k2 in C2[c]:
            # bring to value c: Q(eps^k x) = u^k Q(x)
            for h in V1[v1]:
                s=eps if k1>0 else eps.inv()
                h1=h
                for _ in range(abs(k1)): h1=(h1[0]*s,h1[1]*s)
                for hp in V2[v2]:
                    s2=eps if k2>0 else eps.inv(); h1p=hp
                    for _ in range(abs(k2)): h1p=(h1p[0]*s2,h1p[1]*s2)
                    for sg in (1,-1):
                        hh=(h1p[0]*sg,h1p[1]*sg)
                        res=glue(D,g1,h1,g2,hh)
                        print('A',c,'norm',c.norm(),'#c',len(res))
                        for G3,gens,cc in res:
                            r=evalN(D,G3,gens)
                            if r is None: print(' not classical'); continue
                            cl,per,bas=r
                            dt=check_classical_tp(G3)
                            print(' c',cc,'classes',len(cl),[len(v) for v in per])
                            best=max(best,len(cl))
print('best',best)
