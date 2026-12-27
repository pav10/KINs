import sys
from sympy import symbols, expand, factor, Matrix, simplify
V,k,w=symbols('V k w')
def matP(P):
    M=Matrix([[1,0],[0,1]])
    for x in P: M=M*Matrix([[x,1],[1,0]])
    return M
def run(a,b,c,r,W):
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    M=matP(P); h,g,h2=M[0,0],M[0,1],M[1,1]
    assert expand(M[0,1]-M[1,0])==0
    t=g*h2+k*h; n0=h2**2+k*g
    x=n0-c*c; z=t-a
    Fk=expand(x*x+a*x*z-c*c*z*z)
    A=Fk.coeff(k,2); B=Fk.coeff(k,1); C=Fk.coeff(k,0)
    print(a,b,c,r,W,'disc=',factor(expand(B*B-4*A*C)),' lc=',factor(A))
for (a,b,c) in [(4,4,1),(9,1,3),(4,1,2),(9,9,1)]:
  for r in (0,1):
    run(a,b,c,r,[])
run(4,4,1,0,[w,w])
