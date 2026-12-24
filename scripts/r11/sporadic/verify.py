from common import *
def run(A,q,n,full=True):
    B,c0,disc,D,ok=field(A,q,n)
    if not ok: return None
    g,gc,eta,v1=elems(A,q,n,D,disc)
    one=QF(D,1)
    rec=dict(A=A,q=q,n=n,B=B,D=D)
    # sail list
    if A>1:
        v=[one]
        for j in range(n): v+= [eta*pw(gc,n-j), pw(g,j+1)]
        v.append(eta)
        c=[c0]+[x for j in range(n) for x in (A*q**(2*j), A*q**(2*(n-j-1)))]
    else:
        v=[one]
        for j in range(1,n): v+= [pw(g,j), eta*pw(gc,n-j)]
        v.append(eta)
        c=[c0-2]+[x for j in range(1,n) for x in (q**(2*(n-j)), q**(2*j))]
        c[1]-=1; c[-1]-=1
    L=len(v)-1
    rec['rec_ok']=all(v[i-1]+v[i+1]==v[i]*c[i] for i in range(1,L)) and (eta.conj()*v[L-1]+v[1]==one*c[0]) and min(c)>=2
    fd=FieldData(D)
    etaF=fd.eps if fd.Neps>0 else fd.eps*fd.eps
    rec['eta_fund']=(etaF==eta); rec['Neps']=fd.Neps
    I=indecomposables(D); rec['iota']=len(I); rec['iota_pred']=L
    rec['kappa']=len(fd.class_reps)
    # witness
    wit=None
    k=isqrt(B)
    if k*k==B and n%2==0:
        d=eta; a=pw(g,n); sq=E(d,QF(D,0),one)
        z1=E(d,a,QF(D,0)); z2=E(d,eta*pw(gc,n//2),one*k)
        gens=[z1,z2,sq*z1,sq*z2]; wit='Bsq-even'
    elif k*k==B and n%2==1 and n>=3:
        d=eta*gc; i=2; a=pw(g,i); gg=pw(gc,(n-1)//2)
        th1=E(d,QF(D,0),g*F(1,q))
        z1=E(d,a,QF(D,0)); z2=E(d,one*k,gg)
        gens=[z1,z2,th1*z1,th1*z2]; wit='Bsq-odd'
    elif A==1 and n>=4:
        d=g; i=2; a=pw(gc,i)
        th=E(d,QF(D,0),gc*F(1,q))
        z1=E(d,a,QF(D,0)); z2=E(d,QF(D,-1),one)
        gens=[z1,z2,th*z1,th*z2]; wit='A1'
    if wit and full:
        k,pe,integral,cl=lattice_classes(D,d,a,gens)
        rec.update(wit=wit,classes=k,integral=integral,per_edge=pe)
    return rec
if __name__=='__main__':
    import json
    for x in sys.argv[1:]:
        A,q,n=map(int,x.split(','))
        print(json.dumps(run(A,q,n)),flush=True)
