import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
"""Cross-check of the proof of Conjecture G (proofs.txt Part 1) -- exact integer arithmetic, uses gen.py read-only.
For each even palindrome P: (S1) <a,b> := -det(tau a, b), tau=[[g,-h2],[h,-g]], is symmetric, pd, unimodular;
(S2) <v_k, v_{c-k}> = <v_k, v_{c+1-k}> = 1 (v_k = alpha_k, A-vertices);  for every left frame (j,X):
(S3) hits on E_i <-> g_{v_{c-i}}(u)=1, k_i <= [hit] + [det g = 1];  (S4) Lemma 1: det g_w = 1, disc X non-square
=> T_w = det(w, Phi(.)) definite;  (S5) units lie outside the hit stretch;  (S6) G2(P;j,X) <= c+1."""
import sys, random, math, itertools
sys.path.insert(0,(_R + '/scripts/r17/odd'))
from gen import *
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
def check(P):
    S=sail(P); h,g,h2=S['h'],S['g'],S['h2']; c=S['c']
    tau=lambda v:(g*v[0]-h2*v[1], h*v[0]-g*v[1])
    ip=lambda a,b: -det2(tau(a),b)
    e1,e2=(1,0),(0,1)
    assert ip(e1,e2)==ip(e2,e1) and ip(e1,e1)>0 and ip(e1,e1)*ip(e2,e2)-ip(e1,e2)**2==1      # S1
    V=[S['edges'][k][0] for k in range(c)]+[S['alc']]
    for k in range(c+1): assert ip(V[k],V[c-k])==1                                             # S2
    for k in range(1,c+1): assert ip(V[k],V[c+1-k])==1
    for i in range(c):   # supporting functional of E_i is <v_{c-i},.>
        al,mu,u=S['edges'][i]; assert ip(V[c-i],al)==1 and ip(V[c-i],mu)==0
    pts=points(S,0); nfr=0; g2=0
    for j in range(c):
        al,mu,u=S['edges'][j]
        for X in frames(S,j):
            nfr+=1
            x1,a,x2=X; disc=(x1+x2)**2-4*(x1*x2-a*a); split=math.isqrt(disc)**2==disc
            Q=lambda u1,u2:((u1*u1+u2*u2)*al[0]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[0], (u1*u1+u2*u2)*al[1]+(x1*u1*u1+2*a*u1*u2+x2*u2*u2)*mu[1])
            P10,P01,P11=Q(1,0),Q(0,1),Q(1,1)
            def form(f):
                A=f(P10); C=f(P01); B2=f(P11)-A-C; assert B2%2==0; return A,B2//2,C
            hits=set(count_frame(S,pts,j,X)); g2=max(g2,len(hits))
            hitpts=set(); he=set()
            for lab in hits:
                _,i,kk=lab; he.add(i)
                if kk==0 and i>0: he.add(i-1)
            units=[k for k in range(1,c+1) if (lambda A,B,C:A*C-B*B)(*form(lambda x: ip(V[k],x)))==1]
            for k in units:
                tA,tB,tC=form(lambda x: det2(V[k],x))
                if not split: assert tA*tC-tB*tB>0,(P,j,X,k)                                      # S4
            if split: assert len(units)<=1
            if he:
                p,q=min(he),max(he)
                if not split:
                    for k in units: assert k<=p or k>=q+1,(P,j,X,k,p,q)                          # S5
                assert len(he)+len(units)<=c+1
            assert len(hits)<=c+1                                                                 # S6
    return nfr,g2,c
if __name__=='__main__':
    mode=sys.argv[1]
    tot=0; nP=0; ex=0
    if mode=='exh':
        h0=int(sys.argv[2]); E=int(sys.argv[3])
        it=itertools.product(range(1,E+1),repeat=h0)
    else:
        random.seed(int(sys.argv[2])); N=int(sys.argv[3])
        it=([random.randint(1,random.choice([3,6,12,25])) for _ in range(random.randint(1,7))] for _ in range(N))
    for half in it:
        P=list(half)+list(half)[::-1]
        nfr,g2,c=check(P); tot+=nfr; nP+=1; ex=max(ex,g2-c)
    print(mode,sys.argv[2:],'palindromes',nP,'frames',tot,'max(G2-c)',ex,'all assertions passed')
