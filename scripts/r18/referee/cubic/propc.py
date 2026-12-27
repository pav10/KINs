from fractions import Fraction as Fr
import math
def fibd(N):
    F={-1:1,0:0}
    for k in range(1,N): F[k]=F[k-1]+F[k-2]
    for k in range(-2,-N,-1): F[k]=F[k+2]-F[k+1]
    return F
bad=0; cnt=0
for m in range(11,300,6):
    F=fibd(2*m+10); v,u=F[m],F[m-1]
    E=14*u**3+15*u**2*v+12*u+4*v; kap=13*u**3+16*u**2*v+12*u+4*v
    for s in (0,3,17):
        j=(v+1)//2+v*s; q2=u*u*j; q1=(u+j*E)//v; q0=1-q2-q1; n1=kap*j; n=v*n1
        Q=lambda x,y:q2*x*x+q1*x*y+q0*y*y
        for k in range(0,m//2):
            x0,y0=F[2*k-1],F[2*k]
            assert x0*x0+x0*y0-y0*y0==1
            N=n1*(n*F[2*k+1]-y0*Q(-x0,y0))
            va=F[2*k+1]*(v*v*kap+F[2*k]*(v*u*u*F[2*k-2]+E*F[2*k])); vb=F[2*k]**2*F[m-1-2*k]
            cnt+=1
            if N*v!=n1*(va*j+vb): bad+=1
print('Lemma 3.1 formula checks:',cnt,'failures:',bad)
