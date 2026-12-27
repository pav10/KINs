import sympy as sp, itertools, math
x,n=sp.symbols('x n')
res=[]
for a in [1,2,3]:
  lam=(a+math.sqrt(a*a+4))/2; lamp=-1/lam
  for t in range(0,a+1):
    for q in [1-t,-1-t]:
      F=n*(x**2-a*x-1)*(x-t)+x+q
      for u,v,c in itertools.product(range(-4,5),range(-6,7),[1,-1]):
        if u==0 and v==0: continue
        B=(x-t)*(u*x+v)
        R=sp.expand(sp.resultant(F,n*B+c,x))
        P=sp.Poly(R,n)
        if P.degree()==3 and P.LC() in (1,-1) and all(cf==0 for cf in P.all_coeffs()[1:]) or (sp.simplify(R-n**3)==0 or sp.simplify(R+n**3)==0):
          sB=lambda z: (z-t)*(u*z+v)
          res.append((a,t,q,u,v,c,R, sp.sign(sB(lamp)), sp.sign(sB(lam))))
for r in res: print(r)
