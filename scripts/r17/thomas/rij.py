import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../..'))
import sys, json
import sympy as sp
from collections import Counter
D=_R+'/scripts/r16/thomas/'
x=sp.symbols('x')
def Rij(a,r):
    b=2*a+3
    d,a1,a1p,b1,a2,a2p,b2,g=r
    mu,nu=d[1],d[2]
    L=sp.Matrix([[mu-nu*x, b1[1]-b1[2]*x, b2[1]-b2[2]*x],
                 [b1[1]-b1[2]*x, a1[1]+(b-a1[2])*x-x**2, g[1]-g[2]*x],
                 [b2[1]-b2[2]*x, g[1]-g[2]*x, a2[1]+(b-a2[2])*x-x**2]])
    f=x*(x-a)*(x-b)-1
    q,rem=sp.div(sp.expand(-L.det()),f,x)
    assert rem==0
    return sp.Poly(q,x)
for a in map(int,sys.argv[1:]):
    b=2*a+3
    P=json.load(open(D+'pairsx_%d.json'%a))['pairs']
    rts=[float(t) for t in sp.Poly(x*(x-a)*(x-b)-1,x).nroots()]
    rts.sort(); r1,r2,r3=rts
    H=Counter(); mn=1e9
    for r in P:
        if r[1:4]==r[4:7]: continue
        R=Rij(a,r)
        roots=sorted([complex(t).real for t in R.nroots()])
        psiL,psiR=roots
        fam='A' if tuple(r[0])==(0,2*a,2) else 'o'
        H[(fam, 'psiR>r3' if psiR>r3 else 'psiR<=r3', 'psiL<=0' if psiL<=1e-12 else 'psiL>0')]+=1
        if fam=='o' and psiR<=r3: mn=min(mn,psiR-r3)
    print(a,dict(H))
