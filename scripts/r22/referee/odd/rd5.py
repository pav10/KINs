import sys; sys.set_int_max_str_digits(0)
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
bad=[]; rds=[]
for r in range(0,301):
    L=[1]+[16,1]*r; P=L[::-1]+[17,17]+L; h,g,_,h2=matP(P); A=g*g+16*g*h-16*h*h
    F=isqrt(4*A)+1
    if 4*A-F*F!=-5: bad.append(r)
    if F%5==0: rds.append(r)
print('k=-5 fails at',bad[:5],' RD r (<=300) all ≡1 mod 5:',all(x%5==1 for x in rds),len(rds),'of',len([x for x in range(301) if x%5==1]))
# Cor T1 numerics: c=2..8 l^2+e square? and is k constant?
for c in range(2,9):
    a=c*c;e=a*a+4*c*c;l=2
    ks=[]
    for r in range(4,8):
        L=[1]+[a,1]*r; P=L[::-1]+[a+1,a+1]+L; h,g,_,h2=matP(P); A=g*g+a*g*h-c*c*h*h
        F=isqrt(4*A); F+= (F+1)**2-4*A<4*A-F*F; ks.append(4*A-F*F)
    print('c',c,'l^2+e square',isqrt(l*l+e)**2==l*l+e,'k(4A_r), r=4..7:',ks)
