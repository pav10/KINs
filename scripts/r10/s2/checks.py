import json,sys
from math import isqrt
def issq(n): return n>0 and isqrt(n)**2==n
def inKsq(r,D):  # rational r>0 integer: square in Q(sqrt D)?
    return issq(r) or (r%D==0 and issq(r//D))
def has1mod4(u):
    n=u;p=2
    while p*p<=n:
        if n%p==0:
            if p%4==1: return True
            while n%p==0: n//=p
        p+=1
    return n>1 and n%4==1
def u3pred(D,k):
    N=1+k; ok1=False
    for g in range(1,isqrt(N)+1):
        if N==g*g or N==5*g*g: ok1=True
    return ok1 and not inKsq(1+2*k,D) and not inKsq(k*(1+2*k),D)
def m0pred(D,u,k):
    # some m=0 witness x=g p^2, u-x = g q^2, p != q, with N, kN not in K^2
    for x in range(1,u):
        a2=x*(u-x); a=isqrt(a2)
        if a*a==a2 and 2*x!=u:
            N=1+k*a2
            if not inKsq(N,D) and not inKsq(k*N,D): return True
    return False
R={}
for fn in sys.argv[1:]:
    for l in open(fn):
        r=json.loads(l); R[r['D']]=r
bad3=0;n3=0
stat={}
for D,r in sorted(R.items()):
    u,k,S=r['u'],r['k'],r['S_model']
    if u==3:
        n3+=1
        if (S==4)!=u3pred(D,k) or S==3: bad3+=1; print('u3 mismatch',D,k,S)
    key=('1mod4' if has1mod4(u) else 'no1mod4') if u>=3 else 'u<=2'
    stat.setdefault(key,{}).setdefault(S,0); stat[key][S]+=1
    if has1mod4(u) and m0pred(D,u,k) and S!=4: print('m0 witness but S<4??',D)
    if has1mod4(u) and S<4: print('1mod4 exception',D,u,k,S,'m0pred',m0pred(D,u,k))
print('u=3 fields',n3,'mismatches',bad3); print(stat)
