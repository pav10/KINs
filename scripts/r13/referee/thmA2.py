import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from q import *
from sympy import factorint
for k in range(0,12):
    m=2*k+1; u=5*m+5; t=u*u+1; Rg=R(t,u); D=Rg.D
    x,y,a=4*m+5,m+1,2*m+1
    N1=1+x*t-x*x*u; N2=1+y*t-y*y*u
    sf=lambda n: all(e==1 for e in factorint(n).values())
    cf=cf_quad(t,u,9); assert cf==[t,u,u-1,u,t,u,u-1,u,t]
    G=[[(1,x),(0,a)],[(0,a),(1,y)]]
    det=Rg.add(Rg.mul(G[0][0],G[1][1]),Rg.sc(-1,Rg.mul(G[0][1],G[0][1])))
    eps=det; assert Rg.norm(eps)==1 and Rg.totpos(eps)
    x1,x2=(1,x),(1,y)
    names=['1','eps','x1','x2',"x1'","x2'",'eps x1','eps x2',"eps x1'","eps x2'"]
    els=[(1,0),eps,x1,x2,Rg.conj(x1),Rg.conj(x2),Rg.mul(eps,x1),Rg.mul(eps,x2),Rg.mul(eps,Rg.conj(x1)),Rg.mul(eps,Rg.conj(x2))]
    assert all(Rg.totpos(e) for e in els)
    cl=[]
    for nme,e in zip(names,els):
        for c in cl:
            if sqclass_same(Rg,e,c[0][1]): c.append((nme,e)); break
        else: cl.append([(nme,e)])
    print('k',k,'u',u,'D sqf',sf(D),'N1 sqf',sf(N1),'N2 sqf',sf(N2),'gcds',gcd(D,N1),gcd(D,N2),gcd(N1,N2),'#classes',len(cl),[[n for n,_ in c] for c in cl if len(c)>1])
