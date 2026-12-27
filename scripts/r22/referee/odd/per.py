import sys; sys.path.insert(0,'.')
from cyc2 import cycle
from pts import shape, matP
for (a,b,c,V) in ((16,1,4,100),(16,1,4,633),(9,9,1,40),(8,2,2,50)):
    P=shape(a,b,c,2,(V,V)); h,g,_,h2=matP(P); A=g*g+a*g*h-c*c*h*h
    r=cycle(A,g,h,maxit=3*10**6)
    print((a,b,c,V),'cycle period of Q_P:', None if r is None else r[1])
