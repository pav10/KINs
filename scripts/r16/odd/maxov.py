# maximal overlattice M_max of M_S (b = prod p^{floor(e/2)}); count classes; mirror values appear?
import sys, json
from ovodd import *
def overlattice_max(D,G,d):
    q=lambda k: QF(D,k,0); th=QF(D,F(1,2),F(1,2))
    nf=pari(f'nfinit(x^2-x-{(D-1)//4})')
    c0,c1=co(d,D); de=pari(f'{c0}+{c1}*x')
    fa=pari.idealfactor(nf,de); np_=int(pari.matsize(fa)[0]); bb=pari(1); odd=[]
    for k in range(np_):
        pr=fa[0][k]; e=int(fa[1][k])
        if e%2: odd.append(int(pari.idealnorm(nf,pr)))
        if e//2: bb=pari.idealmul(nf,bb,pari.idealpow(nf,pr,e//2))
    Nb=int(pari.idealnorm(nf,bb))
    return bb,Nb,odd
P=eval(sys.argv[1]); a,b,c,i,r=map(int,sys.argv[2:7]); K=int(sys.argv[8]) if len(sys.argv)>8 else 30
h,g,_,h2=matP(P); t0=(-h2*pow(g,-1,h))%h
for k in range(K):
    t=t0+k*h
    if t%2==0 or t<=max(P): continue
    D,G,d,X,j0=build(P,t,a,b,c,i,r)
    if not sqfree(D): continue
    bb,Nb,odd=overlattice_max(D,G,d)
    print(k, 'D digits',len(str(D)),'N(b)',Nb,'odd-exponent prime norms',odd[:6],flush=True)
