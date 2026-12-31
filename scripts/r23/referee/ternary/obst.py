import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
# residual tau-pair condition H(T)=alpha*T+beta in Q^2, T=2(P a0+Q), over members a0 (D = 2,3 mod 4 squarefree).
# (1) congruence obstruction mod 2^k ; (2) else search members with H = square, print first ones.
import sys, math, cypari2
pari=cypari2.Pari()
sys.path.insert(0,(_R + '/scripts/r21/ternary'))
from members import members
u1,u2,u3,al,be=map(int,sys.argv[1:6]); lim=int(sys.argv[6]) if len(sys.argv)>6 else 0
P,Q,Q1,_=members((u1,u2,u3),2,0)
def isqmod(r,m): return any((t*t-r)%m==0 for t in range(m))
for k in range(2,9):
    M=2**k; L=P*M*4
    ok_res=[]
    for a in range(L):
        if (2*a*Q+Q1)%P: continue
        c0=(2*a*Q+Q1)//P   # mod 4M meaningful
        D=a*a+c0
        if D%4 not in (2,3): continue
        T=2*(P*a+Q); H=al*T+be
        if isqmod(H%M,M): ok_res.append(a%(M*4))
    if not ok_res: print("OBSTRUCTED mod 2^%d"%k, "(shape",(u1,u2,u3),"H",al,be,")"); break
else: print("no 2-adic obstruction up to 2^8; residues e.g.",sorted(set(ok_res))[:8])
if lim:
  n=0
  for m in range(1,lim):
    t=m*m-be
    if t<=0 or t%(2*al): continue
    T=t//al
    if (T//2-Q)%P: continue
    a0=(T//2-Q)//P
    if a0<=0 or (2*a0*Q+Q1)%P: continue
    D=a0*a0+(2*a0*Q+Q1)//P
    if D%4 in (2,3) and pari.issquarefree(D):
        print("member",a0,D,"H=",m,"^2",flush=True); n+=1
        if n>=3: break
