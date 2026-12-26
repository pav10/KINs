import sys; sys.path.insert(0,'.')
from olib import *
from sympy import symbols, factor, Poly
K=symbols('k')
def ndet_poly(P, U, a, j0):
    h,g,h2,t0 = tvals_any(P)
    pts=[]
    for k in range(3):
        t=t0+k*h
        D,y,n0,beta = sail(P,t) if t%2 else (None,None,None,None)
        if D is None:
            # even t: still compute via QF with D'=t^2/4+n0
            D,y,n0,beta = sail(P,t)
        G = frame_gram(beta, j0, [[0,1],[1,a]])
        pts.append(det2(G).norm())
    # interpolate quadratic
    from sympy import interpolate
    return factor(interpolate(list(zip(range(3),pts)),K)), h, t0
for (U,V,a,r,W) in [(10,10,9,1,[]),(10,11,9,1,[]),(11,12,9,1,[]),(10,10,9,1,[1,1]),(4,5,3,1,[]),(3,3,2,1,[]),(3,4,2,2,[1,1])]:
    P=[U]+[a]*(2*r+1)+[V]+W+[V]+[a]*(2*r+1)+[U]
    print(U,V,a,r,W, ndet_poly(P,U,a,1))
