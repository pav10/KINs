import sympy as sp
V,w,a,b,c=sp.symbols('V w a b c')
def matP(P):
    M=sp.eye(2)
    for x in P: M=M*sp.Matrix([[x,1],[1,0]])
    return M
for (aa,bb,cc) in [(9,9,1),(4,4,1)]:
  for r in [0,1]:
    for W in [[],[w,w]]:
        L=[bb]+[aa,bb]*r; P=L[::-1]+[V]+W+[V]+L
        M=sp.expand(matP(P)); h,g,h2=M[0,0],M[0,1],M[1,1]
        A=sp.expand(g**2+aa*g*h-cc**2*h**2); l=sp.factor(sp.expand(h2-cc**2*h+aa*g))
        print((aa,bb,cc),r,W,'A=',sp.factor(A),' l=',l)
        if not W:
            # try A = f^2 + rest with f = sqrt of leading part
            f=sp.Poly(A,V); lc=f.LC(); print('   lc',lc, sp.sqrt(lc))
