import sys, time
sys.path.insert(0,__import__("os").environ.get("SAILS_PATH", __import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "..", "sails")))
import cypari2; pari=cypari2.Pari()
from sails.compute import compute_field
from numchk_lib import check
for a in map(int,sys.argv[1:]):
    b=2*a+3; pol=pari('x^3-%d*x^2+%d*x-1'%(a+b,a*b)); nf=pari.nfinit(pol)
    basis=[[int(c) for c in pari.nfalgtobasis(nf, pari('x^%d'%k))] for k in range(3)]
    t=time.time()
    res=compute_field([-1,a*b,-(a+b),1],tp_only=True, order=basis)
    print('a',a,'index',res.K.order_index, check(res,a),'%.1fs'%(time.time()-t),flush=True)
