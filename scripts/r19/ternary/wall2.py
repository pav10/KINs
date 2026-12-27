"""Thm F certificate: closed limit bounds; for each (u1,u2,u3) report max window points m, number of shapes with
>= 7 points, and whether all of them are orthogonally split (some index decoupled)."""
import sys
from wcount import cfv, shapes, caseA, caseB
def split(Y): return any(all(Y[i][j]==0 for j in range(3) if j!=i) for i in range(3))
def scan(u1,u2,u3):
    tol=1e-9; m=0; big=[]; 
    hiA=u1+1/float(cfv([u2,u3,u2,u1]))
    for Y in shapes(0,u1,u1+1,-tol,hiA+tol):
        p=caseA(u1,u2,u3,Y); m=max(m,len(p))
        if len(p)>=7: big.append(('A',Y,len(p)))
    e=1/float(cfv([u2,u1]))
    for Y in shapes(0,u3,u3+1,-e-tol,u3+e+tol):
        p=caseB(u1,u2,u3,Y); m=max(m,len(p))
        if len(p)>=7: big.append(('B',Y,len(p)))
    ns=[b for b in big if not split(b[1])]
    return m,len(big),ns
if __name__=="__main__":
    U1lo,U1,U2,U3=map(int,sys.argv[1:5])
    for u1 in range(U1lo,U1+1):
        for u2 in range(1,U2+1):
            for u3 in range(1,U3+1):
                m,nb,ns=scan(u1,u2,u3)
                print(u1,u2,u3,"m",m,"n7",nb,"nonsplit",ns[:3],flush=True)
