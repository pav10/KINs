import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""u1 = infinity model for m >= 8 (s = 6, Thm F).  If a window has >= 8 points then E1 is 3-valued (E0, E2 not both,
Cor W1) so P1 = I in the E1-frame basis, M = P0 = I + u2*Y1, A = P2 = (1+u2u3)I - u2*Y1, Y1 integral,
spec Y1 in [-e, u3+e], e = 1/[u2;u1] < 1/u2.  Superset over all u1: spec in (-1/u2, u3+1/u2) (strict).
Need: (M or A) unimodular (= I3, class number one) AND the other with >= 2 norm-1 vectors AND 8 distinct positions.
Positions (relative to vertex beta1 = 0): E0: qf(Y1,y) for M-norm-1 y (<= 0); E1: Y1_ii; E2: u3 + (|z|^2-1)/u2 for A-norm-1 z."""
import sys, itertools
from fractions import Fraction as F
sys.path.insert(0,(_R + '/src'))
from lattice import enum_short_reduced
def det3(m):
    return (m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])
            +m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]))
def posdef(m):
    return m[0][0]>0 and m[0][0]*m[1][1]-m[0][1]**2>0 and det3(m)>0
def n1(m):
    return [v for nv,v in enum_short_reduced(m,1) if nv==1]
def qf(P,y): return sum(y[i]*P[i][j]*y[j] for i in range(3) for j in range(3))
def scan(u2,u3,verbose=False):
    w=2+u2*u3; R=(u3+2)//2+1; hits=[]; best=0; cnt=0
    for d in itertools.combinations_with_replacement(range(0,u3+1),3):
        for a in range(0,R+1):
          for b in range(0,R+1):
            for c in range(-R,R+1):
                Y=[[d[0],a,b],[a,d[1],c],[b,c,d[2]]]
                # spec Y in (-1/u2, u3+1/u2)  <=>  u2*Y + I > 0 and (u2u3+1) I - u2 Y > 0
                M=[[(1 if i==j else 0)+u2*Y[i][j] for j in range(3)] for i in range(3)]
                A=[[(w-1 if i==j else 0)-u2*Y[i][j] for j in range(3)] for i in range(3)]
                if not(posdef(M) and posdef(A)): continue
                dM,dA=det3(M),det3(A)
                if dM!=1 and dA!=1: continue
                cnt+=1
                VM=n1(M); VA=n1(A)
                if min(len(VM),len(VA))<2: continue
                pts=set(Y[i][i] for i in range(3))
                for y in VM: pts.add(qf(Y,y))
                for z in VA:
                    nn=sum(t*t for t in z); assert (nn-1)%u2==0; pts.add(u3+(nn-1)//u2)
                best=max(best,len(pts))
                if len(pts)>=8: hits.append((Y,sorted(pts)))
    return best,cnt,hits
if __name__=="__main__":
    U2,U3lo,U3=map(int,sys.argv[1:4])
    for u2 in range(1,U2+1):
        for u3 in range(U3lo,U3+1):
            b,c,h=scan(u2,u3)
            print(u2,u3,"w",2+u2*u3,"best(unimod-pair configs)",b,"n_unimod",c,"hits8",h[:3],flush=True)
