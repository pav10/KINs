from ovl import *
from edgemodel import field
import sys
D=int(sys.argv[1]); f=field(D); e=f['edges'][int(sys.argv[2]) if len(sys.argv)>2 else 0]; al,mu=e['al'],e['mu']
from mpmath import mpf
m1,m2=emb(mu); a1,a2=emb(al)
lo=max(-a1/m1 if m1>0 else -1e9, -a2/m2 if m2>0 else -1e9); hi=min(-a1/m1 if m1<0 else 1e9, -a2/m2 if m2<0 else 1e9)
print('interval',lo,hi)
import itertools
L=int(floor(lo)); Hh=int(ceil(hi))
best=0; seen=set()
rng=range(L,Hh+1); offr=range(-(Hh-L),(Hh-L)+1)
cnt=0
for y11,y22,y33 in itertools.combinations(rng,3):
  for y12 in offr:
    for y13 in offr:
      for y23 in offr:
        Y=[[y11,y12,y13],[y12,y22,y23],[y13,y23,y33]]
        Gm=[[al*(1 if i==j else 0)+mu*Y[i][j] for j in range(3)] for i in range(3)]
        Gm=[[QF(D,0,0)+x for x in row] for row in Gm]
        try: dt=check_classical_tp(Gm)
        except AssertionError: continue
        nd=int(dt.norm())
        from math import isqrt
        if isqrt(nd)**2!=nd: continue
        cnt+=1
        Dm=Disc(D,Gm)
        if Dm.N>20000: print('skip N',Dm.N,Y); continue
        for S,gens in max_isotropic(Dm):
            if len(S)**2!=Dm.N: continue
            gl=overlattice_gens(Dm,gens)
            r=evalN(D,Gm,gl)
            if r is None: continue
            cl,per,bas=r
            print(Y,'N(det)',nd,'unimod ovl classes',len(cl),[len(v) for v in per]); best=max(best,len(cl))
print('cands',cnt,'best',best)
