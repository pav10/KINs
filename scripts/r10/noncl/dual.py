import sys
sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "scripts/r9/noncl")); sys.path.insert(0,__import__("os").path.join(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "..", "..", ".."), "src"))
from fractions import Fraction as F
from rqf import QF
from edge_nc import edges, delta_of
def rs(D):
    t=1 if D%4==1 else 0
    om = QF(D, F(1, 2), F(1, 2)) if t else QF(D, 0, 1)
    es,s=edges(D); out=[]
    for nu,mu,u in es:
        dl=delta_of(nu,mu)
        # solve r Tr(dl nu)+ s Tr(dl om nu) = 0 ; r Tr(dl mu) + s Tr(dl om mu) = 1
        a11=(dl*nu).trace(); a12=(dl*om*nu).trace(); a21=(dl*mu).trace(); a22=(dl*om*mu).trace()
        det=a11*a22-a12*a21
        r=(-a12)/det; s_=a11/det
        out.append((abs(int(mu.norm())),u,str(nu),str(mu),str(dl),r,s_))
    return out
if __name__=='__main__':
    for D in map(int,sys.argv[1:]):
        for o in rs(D): print(D,o)
