"""Certificate: unimodular ternary over Q(sqrt D), s = 2, with 3 values on both edges (s_sq = 6 = 3s = 2s+2).
Usage: cert_s2.py D y11 y12 y13 y22 y23 y33   (edge E0 of edgemodel.field(D))"""
from ovl import *
from edgemodel import field
from flist import cf_period
from sympy import factorint
import sys, json
D=int(sys.argv[1]); y=list(map(int,sys.argv[2:8]))
Y=[[y[0],y[1],y[2]],[y[1],y[3],y[4]],[y[2],y[4],y[5]]]
fd=field(D); e=fd['edges'][0]; al,mu=e['al'],e['mu']; Z=QF(D,0,0)
G=[[(al if i==j else Z)+mu*Y[i][j] for j in range(3)] for i in range(3)]
dF=check_classical_tp(G)
Dm=Disc(D,G); out=dict(D=D, factor=str(factorint(D)), cf=cf_period(D), s=fd['s'], Y=Y, NdetF=int(dF.norm()), disc_order=Dm.N)
found=[]
for S,gens in max_isotropic(Dm):
    if len(S)**2!=Dm.N: continue
    gl=overlattice_gens(Dm,gens); bas=zbasis(D,gl)
    Bm=[[bform(G,u,v) for v in bas] for u in bas]
    assert all(b.is_integral() for r in Bm for b in r)
    # O-volume: det of Z-trace form = Delta^3 * N(vol)  ; unimodular <=> N(vol)=1
    Tm=[[int(b.trace()) for b in r] for r in Bm]
    from sympy import Matrix
    dz=Matrix(Tm).det(); Delta=D if D%4==1 else 4*D
    cl,per=classes(D,G,bas)
    found.append(dict(gens=[[str(x) for x in Dm.dualvec(g)] for g in gens], detTr=int(dz), Nvol=F(int(dz),Delta**3),
                      classes=[str(c) for c in cl], per_edge=[[str(v) for v in p] for p in per]))
out['overlattices']=found
for f_ in found: f_['Nvol']=str(f_['Nvol'])
print(json.dumps(out,indent=1))
