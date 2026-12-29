# R22/TH: vacuous consistency checks of the D = 1 mod 4 Case A inputs (I1'), (I2'), (I3'), W', R', E'.
# Exact integer arithmetic.  theta = (-1+sqrt D)/2 = (P0+sqrt D)/Q0, P0=-1, Q0=2; omega = (1+sqrt D)/2.
# alpha_k = p_k + q_k*omega, beta_{j,t} = alpha_{j-1} + t alpha_j (j even, 0<=t<a_{j+1}), alpha_{-1} = 1.
import sys
from math import isqrt
def sqfree(n):
    d=2
    while d*d<=n:
        if n%(d*d)==0: return False
        d+=1
    return True
def rho1(n):   # #{u mod 2n : u^2 = D mod 4n}
    return sum(1 for u in range(2*n) if (u*u-D)%(4*n)==0)
def rho2(Q):   # #{P mod Q : P^2 = D mod 2Q}
    return sum(1 for P in range(Q) if (P*P-D)%(2*Q)==0)
def omega(n):
    c=0;d=2
    while d*d<=n:
        if n%d==0:
            c+=1
            while n%d==0: n//=d
        d+=1
    return c+(n>1)
Dmax=int(sys.argv[1]); bad=0; nf=0; maxr=0.0
for D in range(5,Dmax,4):
    if not sqfree(D): continue
    nf+=1; r=isqrt(D); m=(D-1)//4
    N=lambda p,q: p*p+p*q-m*q*q
    P,Q=-1,2; Ps=[];Qs=[];a=[]
    seen={}
    k=0
    while True:
        ak=(P+r)//Q; Ps.append(P);Qs.append(Q);a.append(ak)
        if k>=1:
            # (I3') reduced, parity, 2Q | D-P^2
            if not (0<P<=r and r-P<Q and P%2==1 and Q%2==0 and (D-P*P)%(2*Q)==0): bad+=1; print('I3',D,k,P,Q)
            if (P,Q) in seen: s=k-seen[(P,Q)]; k0=seen[(P,Q)]; break
            seen[(P,Q)]=k
        Pn=ak*Q-P; Qn=(D-Pn*Pn)//Q
        if Qn*Q!=D-Pn*Pn: bad+=1;print('div',D,k)
        P,Q=Pn,Qn; k+=1
    assert k0==1
    # period s of a_1..; extend to 4s+4 terms
    L=4*s+6
    while len(a)<L:
        i=len(a); a.append(a[1+(i-1)%s]); Ps.append(Ps[1+(i-1)%s]); Qs.append(Qs[1+(i-1)%s])
    pm,qm,p0,q0=1,0,a[0],1; pq={-1:(1,0),0:(p0,q0)}
    for i in range(1,L-1):
        p=a[i]*p0+pm; q=a[i]*q0+qm; pq[i]=(p,q); pm,qm,p0,q0=p0,q0,p,q
    for kk in range(-1,L-2):
        if 2*N(*pq[kk])!=(-1)**(kk+1)*Qs[kk+1]: bad+=1;print('Nalpha',D,kk)
    # eta-period: s_eta = s if s even else 2s; j even in [0, s_eta)
    se = s if s%2==0 else 2*s
    orb={}; cntQ={}
    for j in range(0,se,2):
        Qj,Pj=Qs[j+1],Ps[j+1]
        cntQ[(Qj,Pj)]=1
        for t in range(a[j+1]):
            p=pq[j-1][0]+t*pq[j][0]; q=pq[j-1][1]+t*pq[j][1]
            n=N(p,q); u=Qj*t-Pj
            if not ((Qj//2)*n*4==D-u*u): bad+=1;print('I1',D,j,t)
            if not (-r-1<u and u<2*n-r and (Qj<r-u+1)): bad+=1;print('W',D,j,t)   # integer-safe: u>-sqrtD, u<2n-sqrtD, Q<sqrtD-u
            if (u,n) in orb: bad+=1;print('I2',D,j,t)
            orb[(u,n)]=1
            if 4*n>D: bad+=1;print('DS',D)
    # R': per norm counts
    byn={}
    for (u,n) in orb: byn[n]=byn.get(n,0)+1
    for n,c in byn.items():
        b=rho1(n)
        if c>b: bad+=1;print('R',D,n,c,b)
        if b>4*2**omega(n): bad+=1;print('rho1',D,n,b)
    # E': #{k mod s: Q_k = Q} <= rho2(Q)
    byQ={}
    for kk in range(1,s+1): byQ[Qs[kk]]=byQ.get(Qs[kk],0)+1
    for Qv,c in byQ.items():
        b=rho2(Qv)
        if c>b or b>4*2**omega(Qv): bad+=1;print('E',D,Qv,c,b)
        maxr=max(maxr,c/b)
print('fields',nf,'violations',bad,'max E-ratio',maxr)
