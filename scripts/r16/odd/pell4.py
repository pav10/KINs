import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
for (a,b,c,V,W) in [(9,9,1,10,[]),(9,9,1,11,[]),(8,2,2,9,[]),(9,9,1,10,[10,10]),(16,4,2,17,[]),(4,4,1,5,[])]:
  for r in [1,2]:
    L=[b]+[a,b]*r; P=L[::-1]+[V]+W+[V]+L
    h,g,_,h2=matP(P)
    A2=g*g+a*g*h-c*c*h*h
    reg=pari(f"quadregulator({4*A2})") if isqrt(4*A2)**2!=4*A2 else 0
    print(a,b,c,V,W,r,'A2',A2,'reg',float(reg))
