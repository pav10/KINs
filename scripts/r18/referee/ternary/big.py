import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys, time
sys.path.insert(0,(_R + '/src')); sys.path.insert(0,(_R + '/scripts/r15/rank'))
import cypari2; pari=cypari2.Pari()
from rqf import QF
from tern import classes, bform
q,v=14,(1,2,3); k=1227500233342025827321346; M=1297999098186459021885842
c=k*q+1; a=k+q*(k*k+k*q+1)//2; D=a*a+c
P=k*k+q*k+1; R=D//P; assert P*R==D
print("D digits",len(str(D)),"D%4",D%4,"P sqf",pari.issquarefree(P),"R sqf",pari.issquarefree(R))
X=lambda t: q*t*k*k+(q*q*t-q*t*t+2*t)*k+(q*t-t*t+1)
Fs={'X1':X(1),'Y1':X(13),'X4':X(4),'Y4':X(10),'X9':X(9),'Y9':X(5)}
ls={'X1':71,'Y1':79,'X4':89,'Y4':97,'X9':127,'Y9':131}
for n,l in ls.items():
    vals=[(m, (Fs[m]%l==0)) for m in Fs]
    print(n,l,"v_l(F)=1:",Fs[n]%l==0 and Fs[n]%(l*l)!=0,"l|D:",D%l==0,"l|others:",[m for m,b in vals if b and m!=n], "M%l^2:",M%(l*l)==0)
one,z,w=QF(D,1,0),QF(D,0,0),QF(D,0,1); mu,mup=QF(D,a,1),QF(D,a,-1)
G=[[(one if i==j else z)+mu*(v[i]*v[j]) for j in range(3)] for i in range(3)]
Ob=[[mup.inv()*x for x in v]]+[[one if j==i else z for j in range(3)] for i in range(1,3)]
Gn=[[bform(G,x,y) for y in Ob] for x in Ob]
assert all(g.is_integral() for row in Gn for g in row)
t0=time.time()
cl,per=classes(D,Gn)
print("classes",len(cl),[len(p) for p in per],time.time()-t0)
