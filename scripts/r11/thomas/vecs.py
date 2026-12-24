import sys, pickle
import numpy as np
import th
from th import pari
from nf import normal_forms
def cone_vectors(K, L, k):
    """all vectors v (up to sign) of th.Lattice L with Q(v) = rho^k * x_{m,n}; returns list (m,n,coefvec)"""
    a=K.a; rho=K.rho; phi=a-rho; theta=rho*(rho-a); n6=len(L.zb)
    sc=rho**(-k)
    # level functional ell on scaled form: ell(1)=a, ell(phi)=1, ell(theta)=0 ; ell(rho^i * sc)
    def ell(x):
        c=K.coords(x)  # in 1,rho,rho^2 ; rho=a-phi, rho^2=theta+a*rho
        c0,c1,c2=[int(t) for t in c]
        # x = c0 + c1 rho + c2 rho^2 = c0 + (c1+a c2)(a-phi) + c2 theta
        return a*(c0+(c1+a*c2)*a) - (c1+a*c2)
    def cmn(x):
        c0,c1,c2=[int(t) for t in K.coords(x)]
        return (c0+(c1+a*c2)*a, -(c1+a*c2), c2)
    Tg=[[ell(L.B[i][j]*sc) for j in range(n6)] for i in range(n6)]
    V=pari.qfminim(pari.matrix(n6,n6,[x for r in Tg for x in r]), 2*a-1)[2]
    out=[]
    for t in range(len(V)):
        v=[int(V[i,t]) for i in range(n6)]
        q=sum(v[i]*v[j]*L.B[i][j] for i in range(n6) for j in range(n6))*sc
        c,m,n=cmn(q)
        if c==1 and 0<=m<=a-1 and ((m==0 and 0<=n<=a+2) or (m>=1 and 1<=n<=a+3)):
            out.append((m,n,v))
    def gram(out):
        N=len(out); P=np.zeros((N,N),int); Mq=P.copy(); Rr=P.copy()
        for i in range(N):
            for j in range(N):
                b=sum(out[i][2][s]*out[j][2][t]*L.B[s][t] for s in range(n6) for t in range(n6))*sc
                P[i,j],Mq[i,j],Rr[i,j]=cmn(b)
        return P,Mq,Rr
    return out, gram(out)
if __name__=='__main__':
    a=int(sys.argv[1]); thr=int(sys.argv[2]); lim=int(sys.argv[3])
    K=th.Field(a); tg=th.Targets(K)
    res=pickle.load(open(f'full7_{a}.pkl','rb'))
    cnt=0; seen=set()
    for r in res:
        if r[0]>=thr and r[5]==0:
            if r[6] in seen: continue
            seen.add(r[6])
            g=pari.Mod(pari(r[4]),K.pol)
            L=th.free_lattice(K,[[tg.elts[r[2]],g],[g,tg.elts[r[3]]]])
            print('=== s',r[0],'detnorm',r[1])
            for k in (0,1):
                out,(P,Mq,Rr)=cone_vectors(K,L,k)
                print(' k',k,'targets',[(m,n) for m,n,_ in out]); 
                if out: print('P\n',P,'\nMq\n',Mq,'\nRr\n',Rr)
            cnt+=1
            if cnt>=lim: break
