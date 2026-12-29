import sys; sys.path.insert(0,'.')
from pts import shape, matP
def locrep(al,be,ga,n,mod,pr):
    vals=set()
    for p in range(mod):
        for q in range(mod):
            if p%pr==0 and q%pr==0: continue
            if (al*p*p+be*p*q+ga*q*q-n)%mod==0: return True
    return False
divs=[2**i*f for i in range(8) for f in (1,5)]
for r in (0,1,6,11):
    P=shape(16,1,4,r,(17,17)); h,g,_,h2=matP(P); al,be,ga=h,-2*g,16*h-16*g
    ok5=[n for d in divs for n in (d,-d) if locrep(al,be,ga,n,125,5)]
    ok2=[n for d in divs for n in (d,-d) if locrep(al,be,ga,n,512,2)]
    print('r',r,'h mod 5',h%5,'5-adic ok:',sorted(ok5),'\n    2-adic ok:',sorted(ok2),'\n    both:',sorted(set(ok5)&set(ok2)),flush=True)
