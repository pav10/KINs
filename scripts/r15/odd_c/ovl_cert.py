"""Even s: S(K,2) = 2s on non-unimodular members with J = j^2, via M = M_X + j M_X^#.
R1 check (repo exact_sq_classes on an HNF Z-basis of M) + R1-free check (explicit vectors v, w = j eps G^{-1} P v; own arithmetic)."""
import sys, json; sys.path.insert(0,'.')
from olib import *
from ovl import overlattice, check_classical
from indep_c import E, is_square, field as ifield, sail as isail, sqfree_proven, cf_period
from fractions import Fraction as Fr
def indep(P,t,X,jj,r):
    D,y,n0=ifield(P,t); n=len(P); beta=isail(P,t,y,4*n+8)
    al=lambda j: beta(2*j-1); mu=lambda j: beta(2*j)
    G=[[al(1)+mu(1)*X[0][0], mu(1)*X[0][1]],[mu(1)*X[1][0], al(1)+mu(1)*X[1][1]]]
    det=G[0][0]*G[1][1]-G[0][1]*G[1][0]; eps=beta(n)
    assert det==eps*(jj*jj)
    a=X[0][0]+X[1][1]; Xi=[[X[0][0]-a,X[0][1]],[X[1][0],X[1][1]-a]]
    mv=lambda M,v:[M[0][0]*v[0]+M[0][1]*v[1],M[1][0]*v[0]+M[1][1]*v[1]]
    lev={1:[[1,0],[0,1]]}; lev[0]=[mv(Xi,v) for v in lev[1]]
    for j in range(2,r+2): lev[j]=[mv(X,v) for v in lev[j-1]]
    Ginv=[[G[1][1]/det, G[0][1]*(-1)/det],[G[1][0]*(-1)/det, G[0][0]/det]]
    def Q(v): return G[0][0]*v[0]*v[0]+G[0][1]*v[0]*v[1]*2+G[1][1]*v[1]*v[1]
    yp=y.conj(); vals=[]
    # classicality of M = M_X + j M^#: j^2 G^{-1} integral entries
    for row in Ginv:
        for e in row:
            f=e*(jj*jj)
            assert (2*f.A).denominator==1 and (2*f.B).denominator==1 and ((f.A-f.B).denominator==1 if D%4==1 else (f.A.denominator==1 and f.B.denominator==1))
    for j in sorted(lev):
        dl=(E(0,0,D)-mu(j).conj())/(y-yp)
        for v in lev[j]:
            vv=[E(v[0],0,D),E(v[1],0,D)]
            x=Q(vv); assert x.totpos() and (dl*x).tr()==1
            Pv=[vv[1],vv[0]*(-1)]
            w=[ (Ginv[0][0]*Pv[0]+Ginv[0][1]*Pv[1])*eps*jj, (Ginv[1][0]*Pv[0]+Ginv[1][1]*Pv[1])*eps*jj ]
            xw=Q(w); assert xw==eps*x and ((dl/eps)*xw).tr()==1
            vals+= [x,xw]
    reps=[]
    for x in vals:
        if not any(is_square(x*c) for c in reps): reps.append(x)
    return D,len(vals),len(reps)
if __name__=='__main__':
    out=open('ovl_records.jsonl','w')
    a,i,m=9,1,3; X=[[i,m],[m,a-i]]
    for r in range(1,int(sys.argv[1])+1):
      for U in (10,11):
        P=[U]+[a]*(2*r+1)+[U]; h,g,h2,t0=tvals_any(P); dU=U*U-a*U-1
        if h%2==0: continue
        J0=(dU*t0+2*U-a)//h
        cnt=0
        for jj in range(2,3000):
            if (jj*jj-J0)%dU or jj*jj<=J0: continue
            k=(jj*jj-J0)//dU; t=t0+k*h
            if t%2==0: continue
            D,y,n0,beta=sail(P,t)
            if D>10**60 or not sqfree(D): continue
            G=frame_gram(beta,1,X)
            basis,idx=overlattice(D,G,jj)
            cl,pe=exact_sq_classes(D,G,basis)
            Di,nv,ncl=indep(P,t,X,jj,r)
            rec=dict(U=U,r=r,s=2*r+4,j=jj,k=k,t=t,D=str(D),Zindex=int(idx),classical=check_classical(D,G,basis),
                     classes_R1=len(cl),per_edge=pe,indep_values=nv,indep_classes=ncl,s_cf=len(cf_period(D)),sqfree_proven=sqfree_proven(D))
            print(rec,flush=True); out.write(json.dumps(rec)+"\n"); cnt+=1
            if cnt>=2: break
