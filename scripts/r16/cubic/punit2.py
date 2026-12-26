import sympy as sp, itertools, math
x,n=sp.symbols('x n')
for a in [1,2]:
  lam=(a+math.sqrt(a*a+4))/2; lamp=-1/lam
  for t in range(0,a+1):
    for q in [1-t,-1-t]:
      F=sp.Poly(n*(x**2-a*x-1)*(x-t)+x+q,x)
      for B0,B1,B2 in itertools.product(range(-3,4),range(-6,7),range(-6,7)):
        for c in range(-2,3):
          A=sp.Poly(n*(B2*x**2+B1*x+B0)+c,x)
          if A.degree()<1: continue
          R=sp.expand(sp.resultant(F,A))
          d=A.degree()
          if R in (n**d,-n**d):
            print(a,t,q,(B2,B1,B0),c,R,flush=True)
