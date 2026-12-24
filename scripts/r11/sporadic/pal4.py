# all maximal orders whose sail mod eta is 1, v1, beta, eta*v1' with c=(c0; a, c, a), a,c>=2:
# n1=N(v1)=c^2+j(ac-1), c0=(a(ac-2)n1+c)/(ac-1), disc=c0^2-4n1.  kappa=4 with a non-unit in [1] iff n1=q^2 and v1 or v3 in K^x2.
from math import isqrt
from sympy import factorint
def issq(x): return x>=0 and isqrt(x)**2==x
def fund(d):
    if d%4==1: D=d
    elif d%4==0 and (d//4)%4 in (2,3): D=d//4
    else: return False
    return all(e==1 for e in factorint(D).values())
hits=[]; tested=0
for a in range(2,200):
    for c in range(2,200):
        M=a*c-1
        jmin=-(c*c-1)//M
        for j in range(jmin, jmin+4000):
            n1=c*c+j*M
            if n1<=0: continue
            if n1>10**7: break
            if not issq(n1): continue
            q=isqrt(n1)
            num=a*(a*c-2)*n1+c
            if num%M: continue
            c0=num//M; disc=c0*c0-4*n1
            if disc<=0 or c0<3: continue
            trb=a*c0-2; trv3=c*trb-c0
            tested+=1
            sq=[issq(c0-2*q),issq(c0+2*q),issq(trv3-2*q),issq(trv3+2*q)]
            if any(sq):
                hits.append((a,c,j,q,c0,disc,sq,fund(disc)))
print('shapes with N(v1) a square:',tested,' with v1 or v3 a square in K:',len(hits))
for h in hits:
    if h[-1]: print('FUNDAMENTAL',h)
print('non-fundamental examples:',[ (h[0],h[1],h[3],h[5]) for h in hits[:8]])
