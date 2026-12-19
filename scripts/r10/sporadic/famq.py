import sys, json, time
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/kappa"))
from scan_sq import cf
from kappa_test import kappa_test
from sympy import factorint
def DqA(q,A):
    T=A*A*q**4-q*q-1
    num=T*T-4*q*q
    assert num%(A*A)==0
    return num//(A*A)
for q,A in [tuple(map(int,x.split(','))) for x in sys.argv[1:]]:
    if (q*q-1)%A: print(q,A,'A does not divide'); continue
    D=DqA(q,A); f=factorint(D)
    sf=all(e==1 for e in f.values())
    us,Qs,Q0=cf(D)
    print(q,A,D,f,'sqfree',sf,'s',len(us),us[:9],flush=True)
    if sf:
        t=time.time(); r=kappa_test(D); print('  ',{k:r[k] for k in r if k in('kappa','eq','reason','frame','gens','best_restricted','sec')},flush=True)
