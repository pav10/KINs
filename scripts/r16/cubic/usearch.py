import math
sols=[]
for a in range(1,4):
  lam=(a+math.sqrt(a*a+4))/2; lp=-1/lam
  for t in range(0,a+1):
    if not (lp<t<lam): continue
    for c1 in range(1,4):
      for e in (1,-1):
        c0=e-c1*t
        if not (c1*lam+c0>0>c1*lp+c0): continue
        for n in range(3,3000):
          for m in range(-n*t+1, int(-n*lp)):
            N=(m*m+a*m*n-n*n)*(m+t*n)+(c1*m-c0*n)*n
            if abs(N)==1: sols.append((a,t,c1,c0,n,m,N))
for s in sols[:80]: print(s)
print(len(sols))
