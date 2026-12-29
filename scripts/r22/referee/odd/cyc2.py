# independent: full CF cycle of both roots of Q_P; Lagrange (|n| < sqrt(disc)/2 = sqrt A) => reps of n|640 appear as |Q_k|
import sys; sys.path.insert(0,'.')
from pts import shape, matP
from math import isqrt
def cycle(A,P,Q,maxit=10**6):
    sA=isqrt(A); seen={}; Qs=[]; k=0
    while (P,Q) not in seen:
        seen[(P,Q)]=k
        aa=(P+sA)//Q if Q>0 else -((P+sA)//(-Q))-1
        P=aa*Q-P; Q=(A-P*P)//Q; Qs.append(Q); k+=1
        if k>maxit: return None
    st=seen[(P,Q)]; return Qs[st:] , k-st, st
for r in range(1,52,5):
    P_=shape(16,1,4,r,(17,17)); h,g,_,h2=matP(P_); A=g*g+16*g*h-16*h*h
    out=[]
    for (P0,Q0) in ((g,h),(-g,-h)):
        Qs,per,pre=cycle(A,P0,Q0)
        hit=sorted(set(abs(q) for q in Qs if 640%abs(q)==0))
        out.append((per,pre,hit,min(abs(q) for q in Qs)))
    print('r',r,'sqrtA>640',isqrt(A)>640,'(period,preperiod,|Q| dividing 640,min|Q|):',out)
