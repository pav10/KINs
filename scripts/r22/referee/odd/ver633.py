import sys, json; sys.set_int_max_str_digits(0)
from math import isqrt
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
a,b,c=16,1,4
P=[1,16,1,16,1,633,633,1,16,1,16,1]
h,g,_,h2=matP(P)
rec=json.loads(open('s13_16_1_4.jsonl').readline()); t=int(rec['t'][0])
assert (t*g+h2)%h==0; n0=(t*g+h2)//h
x=n0-c*c; z=t-a; F=x*x+a*x*z-c*c*z*z; Y=isqrt(F)
print('admissible',h*n0-g*t==h2,'F square',Y*Y==F and F>0,'t odd',t%2==1,'t>maxP',t>max(P),'n0>c^2',n0>c*c,'t digits',len(str(t)))
# y=[t;P,y]: M = M_t M_P ; y = (m00 y + m01)/(m10 y + m11)
m00,m01,m10,m11=matP([t]+P)
# m10 y^2 + (m11-m00) y - m01 = 0
A2,B2,C2=m10,m11-m00,-m01; Dd=B2*B2-4*A2*C2
# CF of y = (-B2 + sqrt(Dd))/(2A2) exactly
Pp,Q=-B2,2*A2; assert (Dd-Pp*Pp)%Q==0
sD=isqrt(Dd); out=[]
for _ in range(2*(len(P)+1)):
    aa=(Pp+sD)//Q; out.append(aa); Pp=aa*Q-Pp; Q=(Dd-Pp*Pp)//Q
print('CF partial quotients match [t,P]x2:',out==([t]+P)*2)
# relation to t^2+4n0
print('disc/(h^2*...)?  Dd == t^2+4n0 times square?', Dd%(t*t+4*n0)==0, isqrt(Dd//(t*t+4*n0))**2==Dd//(t*t+4*n0))
