from math import isqrt
import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def shape(a,b,c,r,X):
    L=[b]+[a,b]*r; return L[::-1]+list(X)+L
for c in (2,3,4,5,6):
  a,b=c*c,1; e=a*a+4*c*c
  for r in range(0,31):
    P=shape(a,b,c,r,(a+1,a+1)); h,g,_,h2=matP(P)
    A=g*g+a*g*h-c*c*h*h; l=h2-c*c*h+a*g
    F=isqrt(4*A); 
    if (F+1)**2-4*A<4*A-F*F: F+=1
    k=4*A-F*F
    rd=(4*F)%k==0
    if c==4 and r<=27:
        reg=pari.quadregulator(4*A) if r<=26 else None
        print(c,r,'s',len(P)+1,'l',l,'k',k,'RD',rd,'Adig',len(str(A)),'sqrtA',isqrt(A) if A<10**12 else '%.3g'%A**0.5,'R(4A)=%.2f'%float(reg))
    elif r<=10: print(c,r,'l',l,'k',k,'RD',rd)
