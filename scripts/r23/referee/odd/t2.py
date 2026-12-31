from base import *
a,b,c,r,X=4,4,1,1,(7,1,1,7)
d=data(a,b,c,r,X); print(d)
q=(d['h'],-2*d['g'],d['h']*c*c-a*d['g']); fd=formD(d,a,c); print(q,fd,gcd(*q),gcd(*fd), pari.factor(d['A']))
Qq=Q(q);F=Q(fd)
print(equiv(Qq*Qq,F), equiv(Qq*Qq,F**-1), pari.qfbred(Qq*Qq), pari.qfbred(F))
