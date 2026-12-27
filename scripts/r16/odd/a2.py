import sympy as sp
V,k,a,c=sp.symbols('V k a c')
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=sp.expand(p*x+q),p,sp.expand(r*x+s),r
    return p,q,r,s
for r in [0,1]:
  for (aa,b,cc) in [(9,9,1),(a,a,1)]:
    L=[b]+[aa,b]*r
    P=L[::-1]+[V,V]+L
    h,g,g2,h2=matP(P)
    A2=sp.factor(g**2+aa*g*h-cc**2*h**2)
    e=sp.factor(h2-cc**2*h+aa*g)
    print(r,aa,'h=',sp.factor(h),' A2=',A2,' e=',e, ' det=',sp.expand(h*h2-g*g2))
