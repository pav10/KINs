import sys; sys.path.insert(0,'.')
from pts import analyse, shape, matP, pari
for (a,b,c,r,X) in [(9,9,1,0,(10,10)),(9,9,1,1,(12,12)),(9,9,1,1,(10,10))]:
    d=analyse(a,b,c,r,X)
    print((a,b,c,r,X),'l',d['l'],[(x['n'],x['period'],x['good'][:3]) for x in d['res']][:6])
# count raw reps for the c=4 RD shapes
for r in (1,6,11):
    P=shape(16,1,4,r,(17,17)); h,g,_,h2=matP(P); l=h2-16*h+16*g
    tot=0; ns=[]
    for d in pari.divisors(640):
        for n in (int(d),-int(d)):
            k=len(pari.qfbsolve(pari.Qfb(h,-2*g,16*h-16*g),n,1)); tot+=k
            if k: ns.append(n)
    print('r',r,'#orbits of reps of n|640 (both signs):',tot,'n:',ns)
# Nagell brute force at r=1 (independent of qfbsolve): u^2 - A q^2 = h n, u = h p - g q
from math import isqrt, gcd
P=shape(16,1,4,1,(17,17)); h,g,_,h2=matP(P); a,c=16,4; A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
u=pari.quadunit(4*A); x1=int(pari.real(u)); y1=int(pari.imag(u)); assert x1*x1-A*y1*y1==1
print('r=1: A',A,'h',h,'g',g,'eps=',x1,y1)
found=[]
for d in pari.divisors(640):
  for n in (int(d),-int(d)):
    N=h*n; B=isqrt(y1*y1*abs(N)//(2*(x1-1)))+2
    for q in range(0,B+1):
        s=A*q*q+N
        if s<0: continue
        uu=isqrt(s)
        if uu*uu!=s: continue
        for U in (uu,-uu):
            if (U+g*q)%h==0:
                p=(U+g*q)//h
                if gcd(p,q)==1:
                    X=p*p+c*c*q*q; Z=2*p*q+a*q*q
                    found.append((n,p,q,(l*X)%n==0 and (l*Z)%n==0))
print('Nagell reps (n,p,q,congruence ok):',found)
