from math import isqrt, log10
def prod(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def sqf(n):
    n=abs(n); f=1; d=2
    while d*d<=n and d<10**6:
        while n%(d*d)==0: n//=d*d
        d+=1
    return n
for (a,b,c,V) in [(4,4,1,7),(4,4,1,5),(9,9,1,10)]:
    for r in range(4):
        L=[b]+[a,b]*r; P=L[::-1]+[V,V]+L
        h,g,_,h2=prod(P); A=g*g+a*g*h-c*c*h*h
        print(a,b,c,V,r,'A=',A,'log10A=%.1f'%log10(A),'log10h=%.2f'%log10(h),'l=',h2-c*c*h+a*g, 'sqfree(A) small part', sqf(A) if A<10**14 else '-')
    # k* integrality / t=a admissible?
    for r in range(3):
        L=[b]+[a,b]*r; P=L[::-1]+[V,V]+L
        h,g,_,h2=prod(P); print(' k*=(a-g h2)/h integral?', (a-g*h2)%h==0, ' a mod h vs t0', a%h, (g*h2)%h)
