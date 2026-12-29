# X with l^2 + e a square (necessary for an r-uniform Richaud-Degert structure A_r = f_r^2 + k)
import itertools
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
abcs=[(4,4,1),(8,8,1),(9,9,1),(12,12,1),(8,2,2),(12,3,2),(16,4,2),(20,5,2),(24,6,2),(27,3,3),(36,4,3),(16,1,4),(32,2,4),(48,3,4)]
for (a,b,c) in abcs:
    e=a*a+4*c*c
    for half in range(0,4):
        for u in itertools.product(range(1,40 if half<=1 else 12),repeat=half):
            for V in range(a+1,a+400):
                X=(V,)+u+u[::-1]+(V,)
                Lb=[b]; P=Lb+list(X)+Lb   # l depends only on X (Lemma P1(c)); r=0 shape
                h,g,_,h2=matP(P); l=h2-c*c*h+a*g
                if l!=0 and isqrt(l*l+e)**2==l*l+e: print((a,b,c),X,'l=',l,'e=',e)
