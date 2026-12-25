"""EMPIRICAL: longest 2-periodic stretch (upper bound for any flanked constant run length r) in the CF of sqrt(p)
for the R3 record primes (docs/11_R3.md table), compared with nu* = certified s_sq of one lattice.
Outcome meaning: if r_max is far below nu*, values of one lattice are NOT explained by runs (values on many edges outside runs)."""
from math import isqrt, log
def cf_sqrt(D):
    a0=isqrt(D); P,Q=0,1; out=[]
    while True:
        P=a0*Q-P if not out else a*Q-P
        Q=(D-P*P)//Q; a=(a0+P)//Q; out.append(a)
        if a==2*a0: return a0,out
def longest_run(per):
    # per = a_1..a_s (s even), sail: u_j = a_{2j+1}(odd positions 1,3,..), b_j = a_{2j}. cyclic.
    s=len(per); best=0
    seq=per*3
    for st in range(s):
        # run starting at an odd index position st (0-based index st corresponds to a_{st+1})
        if st%2==1: continue  # need a_{odd}: 0-based even
        a=seq[st]; 
        if st==0: bprev=seq[s-1]
        else: bprev=seq[st-1]
        r=0; i=st
        while i+1<len(seq) and seq[i]==a and seq[i+1]==bprev and r<s: r+=1; i+=2
        best=max(best,r)
    return best
rec=[(19,6),(43,8),(163,12),(331,20),(2731,24),(5419,28),(12511,36),(30871,38),(44851,40),(61051,48),(98179,52),(294319,56),(636931,60),(814531,64)]
for p,nu in rec:
    a0,per=cf_sqrt(p); s=len(per)
    print(p,'s=',s,'nu*=',nu,'r_max<=',longest_run(per),'ln(4p)=%.2f'%log(4*p),'nu*/ln4p=%.2f'%(nu/log(4*p)), 'max quotient',max(per[:-1]) if s>1 else None)
