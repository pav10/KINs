import os as _os, sys as _sys
_HERE = _os.path.dirname(_os.path.abspath(__file__)); _ROOT = _os.path.join(_HERE, "..", "..", "..")
for _p in ("scripts/r11/edges", "scripts/r11/thomas", "scripts/r9/thomas", "scripts/r11/sporadic", "scripts/r12/s34", "scripts/r12/visibility", "src"):
    _sys.path.append(_os.path.join(_ROOT, _p))
from q import *
from sympy import factorint, symbols, Poly, expand, discriminant, factor_list, resultant
k=symbols('k')
m=2*k+1; u=5*m+5; t=u*u+1; x,y=4*m+5,m+1
fs=[expand(u+1),expand((t*t+4*u)/(u+1)).simplify(),expand(1+x*t-x*x*u),expand(1+y*t-y*y*u)]
fs[1]=Poly(expand(t*t+4*u),k).div(Poly(u+1,k))[0].as_expr()
F=expand(fs[0]*fs[1]*fs[2]*fs[3])
print([factor_list(f) for f in fs])
print('irreducible factors degs:',[ (Poly(g,k).degree(),e) for g,e in factor_list(F)[1]], 'content',factor_list(F)[0],'disc!=0',discriminant(F,k)!=0)
for i in range(4):
    for j in range(i): print('res',j,i,factorint(abs(resultant(fs[i],fs[j],k))))
Fp=Poly(F,k)
for p in (2,3,5,7,11,13,17):
    good=[kk for kk in range(p*p) if Fp.eval(kk)%(p*p)!=0]
    print('p',p,'classes mod p^2 with p^2 !| F:',len(good),'of',p*p)
# numeric: conjugate vectors, values, counts
cnt=0;tot=0
for kk in range(0,300):
    m_=2*kk+1; u_=5*m_+5; t_=u_*u_+1; Rg=R(t_,u_)
    X=[[4*m_+5,2*m_+1],[2*m_+1,m_+1]]
    G=[[(1,X[0][0]),(0,X[0][1])],[(0,X[1][0]),(1,X[1][1])]]
    # (X-uI)^{-1} = -adj(X-uI) since det=-1
    A=[[X[0][0]-u_,X[0][1]],[X[1][0],X[1][1]-u_]]; assert A[0][0]*A[1][1]-A[0][1]*A[1][0]==-1
    Ai=[[-A[1][1],A[0][1]],[A[1][0],-A[0][0]]]
    Gs=[[Rg.conj(G[i][j]) for j in range(2)] for i in range(2)]
    for i in range(2):
        w=[Rg.add(Rg.sc(Ai[0][i],Gs[r][0]),Rg.sc(Ai[1][i],Gs[r][1])) for r in range(2)]   # G^sigma * Ai e_i
        Qw=(0,0)
        for a_ in range(2):
            for b_ in range(2): Qw=Rg.add(Qw,Rg.mul(Rg.mul(w[a_],w[b_]),G[a_][b_]))
        assert Qw==Rg.conj((1,X[i][i])),(kk,i)
    if kk<40:
        tot+=1
        Fv=int(Fp.eval(kk))
        if all(e==1 for e in factorint(Fv).values()): cnt+=1
print('conj-vector identity ok for k<300; product squarefree for',cnt,'of',tot,'k<40')
