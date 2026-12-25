# Scan odd-period squarefree D for good runs (a=bc^2,b), any flanks, and test unimodularity of the run lattice.
# Outcome: a hit = unimodular frame lattice in an odd period (then frames on R and sigma R); none = EMPIRICAL support.
import sys; sys.path.insert(0,'.')
from olib import *
from flist import cf_period, sqfree_sieve
from math import isqrt
lo,hi=int(sys.argv[1]),int(sys.argv[2])
sf=sqfree_sieve(hi)
def allruns(cf):
    s=len(cf); p=cf+cf; n=s
    us=[p[2*j] for j in range(n)]; bs=[p[2*j+1] for j in range(n)]   # u_j=P~_{2j+1}, b_{j+1}=P~_{2j+2}
    out=[]
    for st in range(n):
        a=us[st]; b=bs[(st-1)%n]
        if a%b or isqrt(a//b)**2!=a//b: continue
        if us[(st-1)%n]<=a: continue
        r=0
        while r<n and us[(st+r)%n]==a and bs[(st+r-1)%n]==b: r+=1
        if r>=n: continue
        if bs[(st+r-1)%n]!=b or us[(st+r)%n]<=a: continue
        out.append((r,a,b,st))
    return out
cnt=0; hits=0; flds=0
for D in range(max(lo,2),hi+1):
    if not sf[D]: continue
    cf=cf_period(D)
    if len(cf)%2==0 or len(cf)<3: continue
    R=allruns(cf)
    if not R: continue
    flds+=1
    P=cf[:-1]; t=cf[-1]
    try:
        DD,y,n0,beta=sail(P,t)
    except AssertionError:
        continue
    if DD!=D: print("mismatch",D,DD); continue
    for (r,a,b,st) in R:
        c=isqrt(a//b)
        al,mu=beta(2*st-1),beta(2*st)
        q=lambda k: QF(D,k,0)
        G=[[al,q(c)*mu],[q(c)*mu,al+q(a)*mu]]
        d=det2(G); cnt+=1
        assert d.is_tot_pos()
        if d.norm()==1:
            hits+=1; print("UNIMODULAR",D,len(cf),(r,a,b,st),cf if len(cf)<40 else ''); sys.stdout.flush()
print("fields with runs",flds,"runs",cnt,"unimodular",hits)
