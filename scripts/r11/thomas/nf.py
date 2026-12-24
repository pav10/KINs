import sys, pickle
from collections import Counter, defaultdict
import th
from th import pari
def normal_forms(K):
    a=K.a; rho=K.rho; phi=a-rho; theta=rho*(rho-a)
    out={}
    for m in range(0,a):
        for n in range(0 if m==0 else 1, a+3 if m==0 else a+4):
            out[(m,n)]=1+m*phi+n*theta
    return out
def table(K, tg):
    """target index -> (k, m, n): elts[i] in rho^k * U^2 * x_{m,n}"""
    NF=normal_forms(K); bynorm=defaultdict(list)
    for key,x in NF.items(): bynorm[int(pari.norm(x))].append((key,x))
    tab={}
    for i,t in enumerate(tg.elts):
        for key,x in bynorm[int(pari.norm(t))]:
            e=t/x
            if all(pari.denominator(c)==1 for c in K.coords(e)):
                k=0 if K.issq(e) else 1
                assert k==0 or K.issq(e/K.rho)
                tab[i]=(k,)+key; break
        else: raise Exception(('nomatch',i))
    return tab
if __name__=='__main__':
    a=int(sys.argv[1]); thr=int(sys.argv[2])
    K=th.Field(a); tg=th.Targets(K); tab=table(K,tg)
    res=pickle.load(open(f'full7_{a}.pkl','rb'))
    seen=Counter()
    for r in res:
        if r[0]>=thr:
            key=tuple(sorted(tab[i] for i in r[6]))
            seen[(r[0],r[1] ,key)]+=1
    for (s,nd,key),c in sorted(seen.items(), key=lambda t:-t[0][0]):
        print(s,'detnorm',nd,'x',c, key, 'classes', sorted(set(tg.cls[i] for i in [j for j in range(len(tg.elts)) if tab[j] in key])))
