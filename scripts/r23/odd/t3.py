from base import *
import sys
def kron(m,p): return int(pari.kronecker(m,p))
def chars(m,A,ps):
    v=[kron(m,p) for p in ps]
    A8=A%8
    if A%4==3: v.append((-1)**((m-1)//2))
    elif A8==2: v.append((-1)**((m*m-1)//8))
    elif A8==6: v.append((-1)**((m-1)//2+(m*m-1)//8))
    elif A%4==0: v.append(None)  # skip
    return tuple(v)
def val(f,A):
    a,b,c=f
    for x in range(0,60):
        for y in range(-60,60):
            if gcd(x,y)!=1: continue
            m=a*x*x+b*x*y+c*y*y
            if m!=0 and gcd(m,2*A)==1: return m
def analyse(a,b,c,r,X):
    d=data(a,b,c,r,X); A,h,g,l,e=d['A'],d['h'],d['g'],d['l'],d['e']
    q=(h,-2*g,h*c*c-a*g)
    if gcd(*q)!=1 or isqrt(A)**2==A: return None
    ps=[int(p) for p in pari.factor(A)[0] if p!=2]
    gq=chars(val(q,A),A,ps)
    fD=Q(formD(d,a,c)); Qq=Q(q)
    # l mod: is A square mod l?
    out=dict(shape=(a,b,c,r,X),Adig=len(str(A)),l=l,A_sq_mod_l=all(kron(A,int(p))!=-1 for p in pari.factor(abs(l))[0] if p!=2) if abs(l)>1 else None)
    hits=[]
    for n0 in pari.divisors(abs(e*l)):
      for n in (int(n0),-int(n0)):
        N=abs(n)
        Bs=[B for B in range(0,2*N,2) if (B*B-4*A)%(4*N)==0] if N>1 else [0]
        for B in Bs:
            C=(B*B-4*A)//(4*n)
            f=(n,B,C)
            if gcd(*f)!=1: continue
            gf=chars(val(f,A),A,ps)
            F=Q(f)
            S=equiv(F*F,fD)
            full=equiv(F,Qq) or equiv(F**-1,Qq)
            hits.append((n,B,gf==gq,S,full))
    out['ngen']=sum(1 for x in hits if x[2]); out['nS']=sum(1 for x in hits if x[3]); out['nGS']=sum(1 for x in hits if x[2] and x[3]); out['nfull']=sum(1 for x in hits if x[4]); out['ncand']=len(hits)
    out['GSlist']=[x[:2] for x in hits if x[2] and x[3]][:8]
    return out
if __name__=='__main__':
    for cs in eval(sys.argv[1]):
        print(analyse(*cs),flush=True)
