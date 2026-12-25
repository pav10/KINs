import sys, random, math
from cm import *
from fractions import Fraction as Fr
cases=[(24701,(0,1,4),(-6,-29,24)),(35113,(0,1,6),(-24,-7,18)),(44581,(0,3,10),(-12,-11,12)),(58145,(0,8,9),(-8,-16,9))]
def run(D,A,B,verbose=False):
    kf,t,P,beta,eps=setup(D); n=len(P); s=n+1; c=n//2
    assert kf.norm(eps)==-1
    d1=sum(a*a for a in A); d2=sum(b*b for b in B); assert d1*d2==D
    Y,Bv=lattice(D,A,B,kf,eps)
    E=[tuple(int(i==j) for j in range(4)) for i in range(4)]
    G=[[Bv(E[i],E[j]) for j in range(4)] for i in range(4)]
    # integrality of B values (classical): entries in O: 2u, 2v integers same parity
    for i in range(4):
        for j in range(4):
            u,v=G[i][j]; assert (2*u).denominator==1 and (2*v).denominator==1 and (2*u-2*v)%2==0
    # (i) L_A similitude multiplier d1 and O-linearity
    La=LA(A); Ap=lambda x: tuple(sum(La[i][j]*x[j] for j in range(4)) for i in range(4))
    for i in range(4):
        for j in range(4):
            assert Bv(Ap(E[i]),Ap(E[j]))==(G[i][j][0]*d1,G[i][j][1]*d1)
    # commutation with Y
    import numpy as np
    assert (np.array(La)@np.array(Y)==np.array(Y)@np.array(La)).all()
    # (ii) det classes
    okd=True; nsq=True
    for i in range(4):
        for j in range(i+1,4):
            det=(G[i][i][0]*0,0)
            det=kf.mul(G[i][i],G[j][j]); o=kf.mul(G[i][j],G[i][j]); det=(det[0]-o[0],det[1]-o[1])
            if det==(0,0): continue
            okd&=kf.issq(kf.mul(det,(Fr(1,d1),0))); nsq&=not kf.issq(det)
    # Cor 1.1 on all edges: edges E_j = [beta_{2j-1}, + u mu], mod eta: j=0..n (use Pt for j>c)
    Pt=[t]+P+[t]+P
    bet=dict(beta)
    for i in range(n+1,2*n+2): bet[i]=(bet[i-2][0]+Pt[i]*bet[i-1][0],bet[i-2][1]+Pt[i]*bet[i-1][1])
    viol=0; checks=0; twov=[]
    for j in range(n+1):
        al,mu=bet[2*j-1],bet[2*j]; u=Pt[2*j+1]
        Q=int(-kf.norm(mu))
        # delta: Tr(d mu)=0, Tr(d al)=1 ; d=(p,q): 2(p mu0 + q mu1 D)=0, 2(p a0 + q a1 D)=1
        a0,a1=al; m0,m1=mu
        det=a0*m1*D-a1*D*m0
        p=Fr(m1*D,2*det); q=Fr(-m0,2*det)
        dl=(p,q)
        T=[[kf.tr(kf.mul(dl,G[i][k])) for k in range(4)] for i in range(4)]
        assert all(v.denominator==1 for r in T for v in r)
        vecs=fp(T)
        vals=[]
        for x in vecs:
            vx=Bv(x,x)
            if vx not in vals: vals.append(vx)
        # each value should be on the edge: (vx - al)/mu in Z
        pairs=[]
        for x in vecs:
            if x>tuple(-v for v in x): pairs.append(x)
        if Q>1 and len(vals)==2:
            v1,v2=pairs[0],pairs[1]
            dd=kf.mul(Bv(v1,v1),Bv(v2,v2)); o=kf.mul(Bv(v1,v2),Bv(v1,v2)); dd=(dd[0]-o[0],dd[1]-o[1])
            ok1=kf.issq(kf.mul(dd,(Fr(1,d1),0)))
            Nd=kf.norm(dd); oksq=(Nd>0 and math.isqrt(int(Nd))**2==Nd)
            twov.append((j,Q,ok1,oksq))
            if not ok1 or not oksq: viol+=1
            for pp in factorint(Q):
                if pp==2 or D%pp==0: continue
                checks+=1
                if legendre_symbol(d1%pp,pp)!=1: viol+=1; print('LEG VIOL',D,A,B,j,Q,pp)
    return s,d1,okd,nsq,twov,checks,viol
if __name__=='__main__':
    for D,A,B in cases:
        print(D,run(D,A,B))
