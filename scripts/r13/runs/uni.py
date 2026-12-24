import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
"""Unimodular-only variant of the edge model: lattices (E,X,C) with det G0 = 1 (c^2 = det H).
S = 2s forces such a lattice (Thm 19.1(a)); max over these = S_uni2(K)."""
import sys,json,time,signal
from math import isqrt
from multiprocessing import Pool
import edgemodel as em
from edgemodel import field, edge_orbits, evaluate, classes, mm
def lattices_uni(e):
    Q, tau, t1, t2, nth = e['Q'], e['tau'], e['t1'], e['t2'], e['nth']
    for x1, x2, a in em.X_iter(e):
        X = [[x1,a],[a,x2]]
        N = [[t1*(i==j)+t2*X[i][j] for j in range(2)] for i in range(2)]
        N2 = mm(N,N)
        QH = [[tau*N[i][j]-nth*(i==j)-N2[i][j] for j in range(2)] for i in range(2)]
        H = [[QH[i][j]//Q for j in range(2)] for i in range(2)]
        dH = H[0][0]*H[1][1]-H[0][1]**2
        c = isqrt(dH)
        if c*c != dH: continue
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
def run_uni(D):
    fld = field(D); reps, sig = edge_orbits(fld)
    best = 0; wit = None; nlat = 0; kmax = 0; pats = {}
    for ei in reps:
        e = fld['edges'][ei]
        for X, C, G0, T, Mmu, c in lattices_uni(e):
            nlat += 1
            ev = evaluate(fld, e, T, Mmu)
            n = classes([v for _, vs in ev for v in vs])
            ks = tuple(k for k, _ in ev)
            n2 = sum(1 for k in ks if k == 2)
            key=(n2,n); pats[key]=pats.get(key,0)+1
            if (n, n2) > (best, kmax) :
                best = n; kmax = n2; wit = dict(edge=ei, X=X, C=C, k=ks, nv=[len(v) for _, v in ev])
    return dict(D=D, s=fld['s'], Ne=fld['Ne'], Q=[e['Q'] for e in fld['edges']], u=[e['u'] for e in fld['edges']], Suni=best, wit=wit, nlat=nlat,
                pats=sorted([list(k)+[v] for k,v in pats.items()]))
class TO(Exception): pass
def h(*a): raise TO()
TMAX=300
def work(line):
    p=line.split(); D=int(p[0]); s=int(p[1]); cf=list(map(int,p[2:]))
    signal.signal(signal.SIGALRM,h); signal.alarm(TMAX)
    t=time.time()
    try:
        r=run_uni(D); signal.alarm(0)
    except TO:
        return dict(D=D,s=s,cf=cf,timeout=True)
    r['cf']=cf; r['sec']=round(time.time()-t,1)
    return r
if __name__=='__main__':
    lines=[l for l in open(sys.argv[1]) if l.strip()]
    out=sys.argv[2]; TMAX=int(sys.argv[3]); nproc=int(sys.argv[4])
    done=set()
    try:
        for l in open(out): done.add(json.loads(l)['D'])
    except FileNotFoundError: pass
    lines=[l for l in lines if int(l.split()[0]) not in done]
    with Pool(nproc) as p:
        for r in p.imap_unordered(work,lines,chunksize=1):
            open(out,'a').write(json.dumps(r)+'\n')
            print(r['D'],r['s'],r.get('u'),r.get('Suni'),r.get('nlat'),r.get('sec'),'TIMEOUT' if r.get('timeout') else (r['wit'] or {}).get('k'),flush=True)
