import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""m2 over UNIMODULAR model lattices only (n = det G0 = 1, i.e. c^2 = det H). Records pattern of two-value edges."""
import sys,json,time
sys.path.insert(0,_HERE)
import edgemodel as em
from edgemodel import *
from math import isqrt
def lattices_n(e, nmax=1):
    Q, tau, t1, t2, nth = e['Q'], e['tau'], e['t1'], e['t2'], e['nth']
    for x1, x2, a in X_iter(e):
        X = [[x1,a],[a,x2]]
        N = [[t1*(i==j)+t2*X[i][j] for j in range(2)] for i in range(2)]
        N2 = mm(N,N)
        QH = [[tau*N[i][j]-nth*(i==j)-N2[i][j] for j in range(2)] for i in range(2)]
        H = [[QH[i][j]//Q for j in range(2)] for i in range(2)]
        dH = H[0][0]*H[1][1]-H[0][1]**2
        for n in range(1,nmax+1):
            if dH % n: continue
            c=isqrt(dH//n)
            if c*c*n!=dH: continue
            for ca in range(1, c+1):
                if c % ca: continue
                cd = c//ca
                for cb in range(cd):
                    Ci = [[cd,-cb],[0,ca]]; C = [[ca,cb],[0,cd]]
                    HC = mm(H, Ci)
                    G0n = mm([[Ci[0][0],Ci[1][0]],[Ci[0][1],Ci[1][1]]], HC)
                    if any(G0n[i][j] % (c*c) for i in range(2) for j in range(2)): continue
                    Zn = mm(mm(C, [[tau*(i==j)-N[i][j] for j in range(2)] for i in range(2)]), Ci)
                    if any(Zn[i][j] % c for i in range(2) for j in range(2)): continue
                    G0 = [[G0n[i][j]//(c*c) for j in range(2)] for i in range(2)]
                    Z = [[Zn[i][j]//c for j in range(2)] for i in range(2)]
                    QHC = [[Q*HC[i][j]//c for j in range(2)] for i in range(2)]
                    T = [[1,0,0,0],[0,1,0,0],[0,0,Q*G0[0][0],Q*G0[0][1]],[0,0,Q*G0[1][0],Q*G0[1][1]]]
                    Mmu = [[N[0][0],N[0][1],QHC[0][0],QHC[0][1]],[N[1][0],N[1][1],QHC[1][0],QHC[1][1]],
                           [C[0][0],C[0][1],Z[0][0],Z[0][1]],[C[1][0],C[1][1],Z[1][0],Z[1][1]]]
                    yield X, C, G0, T, Mmu, c
def run(D,nmax=1,smax=10**9):
    fld=field(D)
    if fld['s']>smax: return None
    reps,sig=edge_orbits(fld)
    best=None;nlat=0;hist={}
    for ei in reps:
        e=fld['edges'][ei]
        for X,C,G0,T,Mmu,c in lattices_n(e,nmax):
            nlat+=1
            ev=evaluate(fld,e,T,Mmu)
            v=[len(vs) for _,vs in ev]; m2=sum(1 for x in v if x>=2)
            hist[m2]=hist.get(m2,0)+1
            if best is None or m2>best['m2']:
                best=dict(m2=m2,n=detG(G0),edge=ei,X=X,C=C,v=v,ssq=classes([x for _,vs in ev for x in vs]))
    return dict(D=D,s=fld['s'],Ne=fld['Ne'],m2=best['m2'] if best else 0,best=best,nlat=nlat,hist=sorted(hist.items()),Q=[e['Q'] for e in fld['edges']],u=[e['u'] for e in fld['edges']])
if __name__=='__main__':
    out=sys.argv[1]; nmax=int(sys.argv[2])
    for D in map(int,sys.argv[3:]):
        t=time.time(); r=run(D,nmax)
        if r is None: continue
        r['sec']=round(time.time()-t,1)
        open(out,'a').write(json.dumps(r)+'\n')
        print(D,r['s'],'m2',r['m2'],r['nlat'],r['sec'],r['best'] and r['best']['v'],flush=True)
