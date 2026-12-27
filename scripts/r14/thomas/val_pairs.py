"""Validation of dom.py's pair finder: on seed lattices (scan2 seeds, nu=1,2) collect every pair of cone-0 dominoes
{x,x+d},{z,z+d} (same d, p(x,z)=0) and check it is in dom.PAIRS."""
import sys, os
R=__import__('os').path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), '..', '..')
for p in ("r11/edges","r11/thomas","r9/thomas","r11/sporadic","r12/s34","r12/visibility","r12/thomas"):
    sys.path.append(os.path.join(R,p))
sys.path.append(os.path.join(R,'..','src'))
sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np, th
from th import pari
from vecs import cone_vectors
import dom
a=int(sys.argv[1]); K=th.Field(a); rho=K.rho; theta=rho*(rho-a); b=2*a+3
dom.enumerate_configs(a)
P=set()
for r in dom.PAIRS:
    d,a1,a2,b1,c1,c2,b2,g=r
    P.add((d,a1,a2,b1,c1,c2,b2,g)); P.add((d,c1,c2,b2,a1,a2,b1,g))
def cmn(c0,c1,c2): return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
found=0; miss=0; nl=0
for nu in (1,2):
  for i in range(0,a+4):
    for k in (range(i,a+4) if nu==1 else range(0,2*b+1)):
        ei=1+i*theta; ej=nu+k*theta
        if not K.tp(ej): continue
        t=0
        while True:
            g=t*theta; dd=ei*ej-g*g
            if not K.tp(dd): break
            G=[[ei,g],[g,ej]]; nd=int(pari.norm(dd))
            F0=th.free_lattice(K,G); lats=[F0]
            if not all(e<2 for e in pari.factor(nd)[1]):
                cb=[th.vec_coords(K,v) for v in F0.zb]
                ml,ns=th.maximal_overlattices(K,G,cb,limit=3000)
                lats=[th.lattice_from_cbasis(K,G,cbm) for cbm,sk in ml]
            for L in lats:
                nl+=1
                o0,_=cone_vectors(K,L,0)
                Bc=np.array(L.Bc.tolist(),dtype=object)
                def B(x,y): return cmn(*[int(np.array(x,dtype=object)@Bc[:,:,s]@np.array(y,dtype=object)) for s in range(3)])
                vs=[np.array(v,dtype=object) for _,_,v in o0]; vs=vs+[-v for v in vs]
                dmap={}
                for x in vs:
                    for y in vs:
                        d=y-x
                        if not any(d): continue
                        if B(d,d)[0]==0: dmap.setdefault(tuple(d),[]).append(x)
                for d,xs in dmap.items():
                    d=np.array(d,dtype=object); dl=B(d,d)
                    for x in xs:
                        for z in xs:
                            if B(x,z)[0]!=0: continue
                            key=(dl,B(x,x),B(x+d,x+d),B(x,d),B(z,z),B(z+d,z+d),B(z,d),B(x,z))
                            if key in P: found+=1
                            else:
                                miss+=1
                                if miss<5: print('MISS',key)
            t+=1
print('a',a,'lattices',nl,'pairs found',found,'missed',miss)
