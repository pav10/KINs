import sympy as sp
V,w=sp.symbols('V w')
def matP(P):
    M=sp.eye(2)
    for x in P: M=M*sp.Matrix([[x,1],[1,0]])
    return M
for (aa,bb,cc) in [(4,4,1),(9,9,1),(1,1,1),(4,1,2),(8,2,2),(3,3,1)]:
  for r in [2]:
    for W in [[],[w,w]]:
        L=[bb]+[aa,bb]*r; P=L[::-1]+[V]+W+[V]+L
        M=sp.expand(matP(P)); h,g=M[0,0],M[0,1]
        A=sp.expand(g**2+aa*g*h-cc**2*h**2)
        p=sp.Poly(A,V); c4,c3,c2,c1,c0=[p.coeff_monomial(V**k) for k in (4,3,2,1,0)]
        al=sp.sqrt(sp.factor(c4)); al=sp.simplify(al)
        be=sp.simplify(c3/(2*al)); ga=sp.simplify((c2-be**2)/(2*al))
        rem=sp.factor(sp.expand(A-(al*V**2+be*V+ga)**2))
        print((aa,bb,cc),r,W,' f=',sp.factor(al),'V^2 +',sp.factor(be),'V +',sp.factor(ga),'\n   rem=',rem)
