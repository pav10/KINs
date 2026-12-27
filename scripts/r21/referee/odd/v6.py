import sys; sys.set_int_max_str_digits(0)
from math import gcd, isqrt
import cypari2; pari=cypari2.Pari(); pari.allocatemem(10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,V,W):
    L=[b]+[a,b]*r; return L[::-1]+[V]+list(W)+[V]+L
cnt=0
for (a,b,c) in [(4,4,1),(8,2,2),(6,6,1),(9,9,1),(16,4,2)]:
  for r in (0,1,2):
    for V in range(a+1,a+25):
        P=shape(a,b,c,r,V,[]); h,g,_,h2=matP(P); Q=(h,-2*g,h*c*c-g*a); ct=gcd(gcd(Q[0],Q[1]),Q[2])
        A=g*g+a*g*h-c*c*h*h
        if ct>1 and A>0 and isqrt(A)**2!=A:
            u4=pari.quadunit(4*A); uA=pari.quadunit(A) if A%4 in (0,1) else None
            T4=int(pari.trace(u4)); 
            n4=int(pari.norm(u4)); 
            TA=int(pari.trace(uA)); nA=int(pari.norm(uA))
            # compare units: find k with uA^k (norm +1 version) = u4 (norm+1)
            u4p=u4 if n4==1 else u4*u4; uAp=uA if nA==1 else uA*uA
            k=1; w=uAp
            while abs(int(pari.trace(w)))<abs(int(pari.trace(u4p))) and k<10: w=w*uAp;k+=1
            cnt+=1
            if k>1: print((a,b,c),r,V,'content',ct,'k=',k)
print('content>1 shapes',cnt)
try: print(pari('qfbsolve(Qfb(2,0,-6),2,1)'))
except Exception as e: print('err',e)
