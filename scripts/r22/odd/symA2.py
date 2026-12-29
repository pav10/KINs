import sympy as sp
V,w,k=sp.symbols('V w k')
def matP(P):
    M=sp.eye(2)
    for x in P: M=M*sp.Matrix([[x,1],[1,0]])
    return M
for (aa,bb,cc) in [(4,4,1),(9,9,1),(1,1,1),(4,1,2)]:
  for r in [0,1,2]:
    for W in [[],[w,w]]:
        L=[bb]+[aa,bb]*r; P=L[::-1]+[V]+W+[V]+L
        M=sp.expand(matP(P)); h,g,h2=M[0,0],M[0,1],M[1,1]
        A=sp.expand(g**2+aa*g*h-cc**2*h**2); l=sp.factor(sp.expand(h2-cc**2*h+aa*g))
        f=sp.Poly(A,V)
        print((aa,bb,cc),r,W,'lcV=',sp.factor(f.LC()),'deg',f.degree(),' l=',l)
        if r==0 and not W: print('   A=',sp.factor(A))
