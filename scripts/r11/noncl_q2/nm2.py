import cypari2, sys
pari=cypari2.Pari()
def has_m2(D):
    """element of O_K of norm -2 ?  returns (m,n) with mu=m+n sqrtD (D=2,3 mod 4) or (m+n sqrtD)/2"""
    bnf=pari.bnfinit(pari('x^2-%d'%D),1)
    s=pari.bnfisintnorm(bnf,-2)
    if len(s)==0: return None
    c=pari.Vec(pari.lift(s[0])) if False else s[0]
    p=pari.Vecrev(pari.lift(pari.Mod(c,pari('x^2-%d'%D))) ,2)
    return (p[0],p[1])
if __name__=='__main__':
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    for D in range(lo,hi):
        if pari.issquarefree(D) and D%8==1:
            r=has_m2(D)
            if r: print(D,r,pari.factor(D))
