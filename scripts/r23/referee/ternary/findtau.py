import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# members a0 of shape (u1,u2,u3) with N(c1*eps + c0) a rational square (det condition for tau-pair, case (i))
import sys, cypari2
pari=cypari2.Pari()
sys.path.insert(0,(_R + '/scripts/r21/ternary'))
from members import members
u1,u2,u3,c1,c0,lim=map(int,sys.argv[1:7])
P,Q,Q1,_=members((u1,u2,u3),2,0)
# N(c1 x + c0) = c1^2 + c0^2 + c1 c0 T, T = 2(P a0 + Q)
A=c1*c1+c0*c0+2*c1*c0*Q; B=2*c1*c0*P   # m^2 = A + B a0
out=[]
import math
# a0 = (m^2 - A)/B integral, and 2 a0 Q + Q1 = 0 mod P
for m in range(1,lim):
    t=m*m-A
    if t<=0 or t%B: continue
    a0=t//B
    if (2*a0*Q+Q1)%P: continue
    D=a0*a0+(2*a0*Q+Q1)//P
    if D%4 not in (2,3): continue
    if not pari.issquarefree(D): continue
    out.append((a0,D)); print(a0,D,flush=True)
    if len(out)>=int(sys.argv[7]) : break
