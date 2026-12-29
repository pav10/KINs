import sympy as sp
from sympy import sqrt, nsimplify
def realisable(sh, B=3000):
    u1,u2,u3=sh; out=[]
    y=sp.symbols('y',positive=True)
    for b0 in range(1,B):
        cf=[u1,u2,u3,u2,u1,2*b0+1]
        p,pp,q,qq=1,0,0,1
        for c in cf: p,pp=c*p+pp,p; q,qq=c*q+qq,q
        # y=(p y+pp)/(q y+qq): q y^2+(qq-p)y-pp=0
        a,b,c=q,qq-p,-pp; disc=b*b-4*a*c
        # xi=b0+1/y ; y=(-b+sqrt(disc))/(2a); 1/y=2a/(-b+sqrt(disc))=2a(b+sqrt disc)/(disc-b^2)= (b+sqrt disc)/(-2c)
        # xi = b0 + (b+sqrt disc)/(2pp); need 2xi+1 = sqrt(D): rational part 2b0+1+b/pp == 0
        if (2*b0+1)*pp + b != 0: continue
        # sqrt(D) = sqrt(disc)/pp
        if disc % (pp*pp): continue
        D=disc//(pp*pp)
        if D%4==1 and sp.factorint(D) and all(e==1 for e in sp.factorint(D).values()): out.append((b0,D))
        if len(out)>=2: break
    return out
for sh in [(7,1,5),(9,1,5),(6,1,5),(8,1,5)]:
    print(sh, realisable(sh))
