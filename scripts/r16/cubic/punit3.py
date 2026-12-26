import sympy as sp, itertools, math
x,n=sp.symbols('x n')
hits=[]
for a in [1,2,3,4]:
  lam=(a+math.sqrt(a*a+4))/2; lamp=-1/lam
  for t in range(0,a+1):
   for c1 in [1,2,3]:
    for c0 in range(-8,9):
      if not (c1*lam+c0>0 and c1*lamp+c0<0): continue
      if abs(c1*t+c0)!=1: continue
      Fx=n*(x**2-a*x-1)*(x-t)+c1*x+c0
      for u,v in itertools.product(range(-4,5),range(-8,9)):
        if u==0 and v==0: continue
        if not ((u*lam+v)>0 and (u*lamp+v)>0) and not ((u*lam+v)<0 and (u*lamp+v)<0): continue
        for c in [1,-1,2,-2]:
          A=n*(x-t)*(u*x+v)+c
          d=2 if u!=0 else 1
          R=sp.expand(sp.resultant(Fx,A,x))
          if R in (n**d,-n**d):
            hits.append((a,t,c1,c0,u,v,c)); print(a,t,c1,c0,u,v,c,R,flush=True)
