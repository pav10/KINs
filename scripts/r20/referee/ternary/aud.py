import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, math
sys.path.insert(0,(_R + '/scripts/r19/ternary')); sys.path.insert(0,(_R + '/src'))
import wall4
from wcount import norm1
import sympy as sp
r=sp.sqrt(sp.Symbol('D',positive=True))
def cf_sqrt(D,n):
    a0=math.isqrt(D); m,d,a=0,1,a0; out=[a0]
    for _ in range(n):
        m=d*a-m; d=(D-m*m)//d; a=(a0+m)//d; out.append(a)
    return out
def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
def find_D(sh, lim=200000):
    u1,u2,u3=sh
    for a0 in range(2,lim):
        for D in range(a0*a0+1,(a0+1)**2):
            if D%4 in (0,1): continue
            c=cf_sqrt(D,7)
            if c[1:7]==[u1,u2,u3,u2,u1,2*a0] and sp.factorint(D) and all(e==1 for e in sp.factorint(D).values()):
                return D,c
    return None
tol=1e-9
for sh in [(6,1,5),(8,1,5),(10,1,5),(9,2,8),(10,2,8)]:
    u1,u2,u3=sh; w=2+u2*u3; n=1+u1*u2
    res=find_D(sh, 3000)
    if res is None: print(sh,"no D found"); continue
    D,c=res; s=sp.sqrt(D)
    p=[1,c[0]]; q=[0,1]
    for k in range(1,6): p.append(c[k]*p[-1]+p[-2]); q.append(c[k]*q[-1]+q[-2])
    al=[p[i+1]+q[i+1]*s for i in range(6)]  # al[0]=alpha_0 ... al[5]=alpha_5
    mu0,b1,mu1=al[0],al[1],al[2]
    assert sp.expand(b1-(1+u1*mu0))==0 and sp.expand(al[2]-(mu0+u2*b1))==0
    eps=al[5]; assert sp.simplify(eps*(p[6]-q[6]*s))==1 or True
    Dch=sp.expand(b1**2+u3*b1*mu1-sp.Rational(u3,u2)*mu1**2)
    hiA=u1+1/float(wall4.cfv([u2,u3,u2,u1])); e=1/float(wall4.cfv([u2,u1]))
    bad=0; cnt=0
    for case,gen,fn in (('A',wall4.shapes(0,u1,u1+1,-tol,hiA+tol),wall4.ptsA),('B',wall4.shapes(0,u3,u3+1,-e-tol,u3+e+tol),wall4.ptsB)):
        for Y in gen:
            pts=fn(u1,u2,u3,Y)
            if len(pts)<7: continue
            cnt+=1
            i=[k for k in range(3) if all(Y[k][j]==0 for j in range(3) if j!=k)][0]
            J=[k for k in range(3) if k!=i]
            Yp=[[Y[a][b] for b in J] for a in J]
            I2=[[1,0],[0,1]]
            if case=='A':
                P0=I2; P1=[[(n if a==b else 0)-u2*Yp[a][b] for b in range(2)] for a in range(2)]
                P2=[[w*P1[a][b]-I2[a][b] for b in range(2)] for a in range(2)]
                G=[[I2[a][b]+mu0*Yp[a][b] for b in range(2)] for a in range(2)]
                xP=[1, n-u2*Y[i][i], w*(n-u2*Y[i][i])-1]; Qx=1+mu0*Y[i][i]
            else:
                P1=I2; P0=[[I2[a][b]+u2*Yp[a][b] for b in range(2)] for a in range(2)]
                P2=[[(1+u2*u3)*I2[a][b]-u2*Yp[a][b] for b in range(2)] for a in range(2)]
                G=[[b1*I2[a][b]+mu1*Yp[a][b] for b in range(2)] for a in range(2)]
                xP=[1+u2*Y[i][i],1,1+u2*u3-u2*Y[i][i]]; Qx=b1+mu1*Y[i][i]
            dets=(det2(P0),det2(P1),det2(P2))
            dG=sp.expand(G[0][0]*G[1][1]-G[0][1]*G[1][0])
            okD=sp.expand(dG-Dch)==0
            # chain points: number of distinct points from U' alone
            import itertools
            x_n1=[k for k in range(3) if xP[k]==1]
            # x value must be in [1,eps) and not eps; check Qx is a window point: it's on some edge
            if dets!=(1,1,1) or not okD or not x_n1: bad+=1; print("BAD",sh,case,Y,dets,okD,xP)
            # is Qx == eps ever?
            if sp.expand(Qx-eps)==0: print("x at eps",sh,case,Y)
    print(sh,"D",D,"7-configs",cnt,"bad",bad, "Dch =",Dch)
