import sympy as sp
x,y,q2,q1,t,r,u,v=sp.symbols('x y q2 q1 t r u v')
P=(x**2-x*y-y**2)*(x-y)
Q=q2*x**2+q1*x*y+(1-q2-q1)*y**2
n1=q1*v+q2*(v-u)-u
F=sp.expand(v*n1*P+y*Q); f=F.subs(y,1)
sol=sp.solve([f.subs(x,r),sp.diff(f,x).subs(x,r)],[q2,q1],dict=True)[0]
a=sp.factor(sol[q2]); b=sp.factor(sol[q1])
print('q2(r)=',a); print('q1(r)=',b)
# direction from Pinf=(0,u/v)
dq2=a; dq1=sp.factor(b-u/v)
alpha=dq2; beta=sp.factor(dq2+dq1)
print('alpha=',alpha); print('beta=',beta)
print('root -beta/alpha=',sp.factor(-beta/alpha))
