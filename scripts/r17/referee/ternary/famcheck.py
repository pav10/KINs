# independent certificate for N_v = (O^r, I + mu v v^T), mu = a + sqrt D, D = a^2 + c
import sys
from qf import *
from sympy import factorint
def check(a,c,v,verbose=True,sail=True):
    r=len(v); u=sum(x*x for x in v); assert (2*a)%c==0 and 2*a//c==u
    D=a*a+c; f=factorint(D); sqf=all(e==1 for e in f.values())
    a0,per=cf_sqrt(D); s=len(per)
    assert a0==a and per==([u,2*a] if c>1 else [2*a])
    mu=E(D,a,1); mub=mu.conj(); one=E(D,1); Z=E(D,0)
    G=[[(one if i==j else Z)+mu*(v[i]*v[j]) for j in range(r)] for i in range(r)]
    assert all(g.x.denominator==1 and g.y.denominator==1 for row in G for g in row)
    dG=det(G); eta=one+mu*u
    assert dG==eta and eta.norm()==1 and tpdef(G)
    vals=[]
    for i in range(r):
        ei=[one if k==i else Z for k in range(r)]
        fi=[ei[k]+mub*(v[i]*v[k]) for k in range(r)]
        assert all(z.x.denominator==1 and z.y.denominator==1 for z in fi)  # f_i in O^r
        q1=bf(G,ei,ei); q2=bf(G,fi,fi)
        assert q1==one+mu*v[i]**2 and q2==one+mub*v[i]**2
        vals+= [q1,q2]
    # indecomposability: x_t on edge [1,eta] (sail edge from 1 with direction mu, length u); xbar_t = eta^{-1} x_{u-t}
    if sail:
        pts,edges,_=sail_points(D,1)
        assert edges[0][0]==one and edges[0][1]==mu and edges[0][2]==u and edges[0][3]==c
        for i in range(r):
            t=v[i]**2; assert 0<t<u
            assert (one+mu*t) in pts and eta*(one+mub*t)==one+mu*(u-t)
    # is eta a square (c=1) ?
    n=nclasses(vals)
    if verbose: print(dict(D=D,sqfree=sqf,Dmod4=D%4,s=s,r=r,v=v,classes=n,N={x*x:1+c*x*x*(u-x*x) for x in v}))
    return D,sqf,n
if __name__=='__main__':
    a,c=int(sys.argv[1]),int(sys.argv[2]); check(a,c,list(map(int,sys.argv[3:])))
