# Symbolic verification (q an indeterminate) for Family I (A=q^2-1, n=2) and Family II (A=1, n=4).
from sympy import symbols, expand, rem, simplify, factor, Poly, together, cancel
q,g=symbols('q g')
def setup(T):
    m=g**2-T*g+q**2
    R=lambda e: simplify(rem(expand(cancel(together(e))),m,g)) if not cancel(together(e)).as_numer_denom()[1].has(g) else None
    return m,R
def conj(e,T): return e.subs(g,T-g)
def check(name,T,v,c,etaP,extra):
    m,R=setup(T)
    print('==',name)
    # recurrence v_{i-1}+v_{i+1}=c_i v_i, i=1..len-2 ; periodicity
    seq=[1,g]
    for i in range(1,len(v)-1): seq.append(R(c[i]*seq[i]-seq[i-1]))
    print(' sail elements match:',all(R(seq[i]-v[i])==0 for i in range(len(v))))
    print(' eta*eta\'=1:',R(etaP*conj(etaP,T))==0 or R(etaP*conj(etaP,T))==1, R(etaP*conj(etaP,T)))
    print(' c0 = Tr(v1)*? check v_{-1}+v_1 = c0, v_{-1}=eta\'*v_{last-1}:',R(conj(etaP,T)*v[-2]+v[1]-c[0]))
    # w_i = v_{i+1}-v_i, |N|
    for i in range(len(v)-1):
        w=v[i+1]-v[i]; Nw=R(w*conj(w,T)); print('  N(w_%d) ='%i, factor(Nw))
    for k,e in extra.items(): print(' ',k, R(e))
# Family I
A=q**2-1; c0=A*q**4-1; T=A*c0-2
gc=T-g; v1=(1+g)/A
m,R=setup(T)
eta=R(v1*g**2)/q**4
v=[1,v1,g,R(eta*gc),g**2,eta]
# we start recurrence at v0=1, v1 -> need seq start [1,v1]
def check1():
    seq=[1,v1]; c=[c0,A,A*q**2,A*q**2,A]
    for i in range(1,5): seq.append(R(c[i]*seq[i]-seq[i-1]))
    print('== Family I: sail match', all(R(seq[i]-v[i])==0 for i in range(6)), 'eta eta\'', R(eta*conj(eta,T)), 'v_{-1}+v1-c0', R(conj(eta,T)*g**2+v1-c0))
    for i in range(5):
        w=v[i+1]-v[i]; print('  -N(w_%d) ='%i, factor(-R(w*conj(w,T))))
    print('  D =', factor(c0**2-4*q**4))
check1()
# Family II (A=1, n=4)
t=q**8-q**2-1; T2=t
m2,R2=setup(T2); gc2=T2-g
eta2=R2((1+g)*g**4)/q**8   # (1+g)/g'^4 = (1+g) g^4 / q^8
v=[1,g,R2(eta2*gc2**3),g**2,R2(eta2*gc2**2),R2(g**3),R2(eta2*gc2),eta2]
c=[t,q**6-1,q**2,q**4,q**4,q**2,q**6-1]
seq=[1,g]
for i in range(1,7): seq.append(R2(c[i]*seq[i]-seq[i-1]))
print('== Family II: sail match', all(R2(seq[i]-v[i])==0 for i in range(8)), 'eta eta\'', R2(eta2*conj(eta2,T2)), 'v_{-1}+v1-c0', R2(conj(eta2,T2)*v[6]+v[1]-c[0]))
for i in range(7):
    w=v[i+1]-v[i]; print('  -N(w_%d) ='%i, factor(-R2(w*conj(w,T2))))
print('  D =', factor(t**2-4*q**2))
# lattice: L=[[g'^2,-1],[-1,eta g'^2]], x=(g'/q)(1,g'^2): Q(x), B(x,e1), B(x,e2), Q(-eta g'^2 x + q e2)
al=R2(gc2**2); be=R2(eta2*gc2**2)
def B(u,w): return R2(u[0]*al*w[0]-(u[0]*w[1]+u[1]*w[0])+u[1]*be*w[1])
x=(gc2/q, R2(gc2**3)/q)
print('  Q(x)-g\'^3:',R2(B(x,x)-gc2**3),' B(x,e1):',B(x,(1,0)),' B(x,e2):',B(x,(0,1)))
y=(R2(-eta2*gc2**2*x[0]), R2(-eta2*gc2**2*x[1]+q))
print('  Q(-eta g\'^2 x + q e2) - eta g\'^3:', R2(B(y,y)-eta2*gc2**3), ' det L - g:', R2(al*be-1-g))
