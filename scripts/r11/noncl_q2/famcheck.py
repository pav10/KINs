"""Family F1: D = 100 t^2 + 2, t odd >= 3, A=(1,1,0), B=(1,t,7t), mu = 10t + sqrtD.
Per t with 50t^2+1 squarefree: #values, #classes on E, #classes on E u E2 (E2: mu2 = -mu', values 2/mu^2 * values)."""
import sys, math
R=__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", "..")+"/"; sys.path[:0]=[R+'src']
from rqf import QF, same_square_class
from fractions import Fraction as F
from fam import TT, act, dot
import cypari2; pari=cypari2.Pari()
def classes(vals):
    reps=[]
    for v in vals:
        if not any(same_square_class(v,r) for r in reps): reps.append(v)
    return len(reps)
def member(D,m,n,A,B):
    mu=QF(D,m,n); assert mu.norm()==-2
    fs=sorted({-dot(A,act(g,B)) for g in TT})
    v1=[mu*QF(D,f,1)*F(1,2) for f in fs]
    assert all(v.is_integral() and v.is_tot_pos() for v in v1)
    mu2=QF(D,-m,n); v2=[mu2*QF(D,f,1)*F(1,2) for f in fs]
    return len(fs),classes(v1),classes(v1+v2)
if __name__=='__main__':
    T0=int(sys.argv[1]); hist={}; nsf=0; bad=[]
    for t in range(3,T0,2):
        if not pari.issquarefree(50*t*t+1): continue
        nsf+=1
        r=member(100*t*t+2,10*t,1,(1,1,0),(1,t,7*t))
        hist[r]=hist.get(r,0)+1
        if r!=(12,12,24): bad.append((t,r))
    print('odd t in [3,%d): squarefree members %d of %d'%(T0,nsf,(T0-3+1)//2)); print('hist (values, classes on E, classes on E+E2):',hist); print('non-generic:',bad)
