import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, time
sys.path.insert(0,(_R + '/src')); sys.path.insert(0,(_R + '/scripts/r15/rank'))
from fractions import Fraction as F
from rqf import QF, same_square_class, fundamental_unit
from indec import cf_list, indecomposables
from tern import classes, bform
def run(q,v,k,check_indec=False):
    r=len(v); assert v[0]==1 and sum(x*x for x in v)==q
    c=k*q+1; a=k+q*(k*k+k*q+1)//2; D=a*a+c
    from sympy import factorint
    sqf = all(e==1 for e in factorint(D).values())
    cf,_,s=cf_list(D,6)
    one,z,w=QF(D,1,0),QF(D,0,0),QF(D,0,1)
    mu,mup=QF(D,a,1),QF(D,a,-1)
    G=[[(one if i==j else z)+mu*(v[i]*v[j]) for j in range(r)] for i in range(r)]
    # free O-basis of N: v/mu', e_2..e_r
    b0=[mup.inv()*x for x in v]
    Ob=[b0]+[[one if j==i else z for j in range(r)] for i in range(1,r)]
    Gn=[[bform(G,x,y) for y in Ob] for x in Ob]
    assert all(g.is_integral() for row in Gn for g in row), "not classical"
    basis=[tuple(x) for x in Ob]+[tuple(w*y for y in x) for x in Ob]
    # det Gn (r<=5) via fraction-free expansion
    def det(M):
        if len(M)==1: return M[0][0]
        S=z
        for j in range(len(M)):
            m=[row[:j]+row[j+1:] for row in M[1:]]
            S = S + M[0][j]*det(m) if j%2==0 else S - M[0][j]*det(m)
        return S
    dN=det(Gn); eps,_=fundamental_unit(D)
    t0=time.time()
    cl,per=classes(D,G=Gn,basis=[tuple([one if j==i else z for j in range(r)]) for i in range(r)]+[tuple([w if j==i else z for j in range(r)]) for i in range(r)])
    print(f"q={q} v={v} k={k} D={D} sqfree={sqf} cf={cf[:5]} s={s} detN={dN} unit={abs(dN.norm())==1} detN==eps:{dN==eps} classes={len(cl)} per-edge={[len(p) for p in per]} ({time.time()-t0:.1f}s)",flush=True)
    if check_indec:
        ind=indecomposables(D)
        return cl,ind,D
    return cl,D
if __name__=="__main__":
    q=int(sys.argv[1]); v=eval(sys.argv[2])
    for kk in sys.argv[3:]: run(q,v,int(kk))
