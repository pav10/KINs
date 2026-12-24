"""Check: on a non-unit edge E (lambda_E = (c + d sqrt Delta)/2, N = q) of a unimodular lattice, a T_E-norm-1 vector x with
|x|^2 = n has value Q(x) = (y + sqrt Delta)/(2 eps0 lambda_E) with y = (c - 2 q n)/d; and unit edge: y = diag of sqrt(Delta)-matrix."""
import sys
from unimod import *
cnt=0
for D in (130, 370, 985, 24701, 986):
    fld,i0,lam=setup(D); E=fld['edges']; e0=E[i0]
    Dl = D if D%4==1 else 4*D
    sq = QF(D,0,1) if D%4==1 else QF(D,0,2)     # sqrt(Delta)
    eps0 = e0['dlt']*sq
    assert abs(eps0.norm())==1
    for A,B in pairs(D):
        Y=LR(A,B)
        X=[[ (Y[i][j]+(i==j))//2 for j in range(4)] for i in range(4)] if D%4==1 else Y
        for (a,b),e in zip(lam,E):
            c,d=(2*a+b,b) if D%4==1 else (2*a,b)
            q=e['Q']; assert c*c-d*d*Dl==4*q
            Tp=[[a*(i==j)+b*X[i][j] for j in range(4)] for i in range(4)]
            for x in norm1(Tp):
                n=sum(t*t for t in x); m=sum(x[i]*X[i][j]*x[j] for i in range(4) for j in range(4))
                v=n*e0['al']+F(m-n*e0['t1'],e0['t2'])*e0['mu']
                w=v*eps0*QF(D,a,0)*2 + v*eps0*fld['th']*(2*b)      # 2 eps0 lambda v
                y=w-sq
                assert y.b==0
                if d!=0: assert y.a==F(c-2*q*n,d), (D,A,B,x)
                else:
                    yy=(2*m-n*int(fld['th'].trace())) ; assert n==1 and y.a==yy
                cnt+=1
print('checked',cnt,'vectors OK')
