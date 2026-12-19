import sys
sys.path.insert(0,__import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))
import cypari2; pari=cypari2.Pari()
from sails.compute import compute_field
from collections import Counter
for a in map(int,sys.argv[1:]):
    b=2*a+3; pol=pari('x^3-%d*x^2+%d*x-1'%(a+b,a*b)); nf=pari.nfinit(pol)
    basis=[[int(c) for c in pari.nfalgtobasis(nf, pari('x^%d'%k))] for k in range(3)]
    res=compute_field([-1,a*b,-(a+b),1],tp_only=True, order=basis)
    sN=Counter(int(N) for N,_ in res.orthants[0].indecomposables)
    ours=['1']+['1+%d*x*(x-%d)'%(j,a) for j in range(1,a+3)]+['1+(%d-x)*(%d-%d*x)'%(a,a-k,j+1) for j in range(0,a+3) for k in range(1,a)]
    oN=Counter(int(pari.norm(pari.Mod(pari(e),pol))) for e in ours)
    tp=all(min(float(pari.subst(pari(e),'x',r)) for r in pari.polroots(pol).real())>0 for e in ours)
    print(a, 'norm multisets equal:', sN==oN, ' all ours tp:',tp, len(ours))
