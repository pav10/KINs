import cypari2, math, mpmath
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
mpmath.mp.dps=200
m=199; F={0:0,1:1}
for i in range(2,2*m+5): F[i]=F[i-1]+F[i-2]
v=F[m]; u=F[m-1]; t=1; n=v*v
A=(v-1)**2+1; B=(v+1)**2+1; C=(5*v*v-4)-20
print('sqf t,A,B,C:',[bool(pari.issquarefree(x)) for x in (A,B,C)], 'gcd',math.gcd(A,B),'AB%4',A*B%4)
lam=(1+mpmath.sqrt(5))/2
K=0
while lam**(4*(K+1))<=mpmath.mpf(v)**2/mpmath.mpf('3.6'): K+=1
print('theory K (Q3)',K,'-> 2K+1 =',2*K+1,' m-4 =',m-4)
# roots via mpmath
rts=sorted(mpmath.polyroots([n,-2*n,2,n-2,-1],maxsteps=500,extraprec=2000))
eta=lam-rts[3]; print('v^2 eta',mpmath.nstr(eta*v*v,8),' psi4-psi1',mpmath.nstr(rts[3]-rts[0],8),' n psi2',mpmath.nstr(rts[1]*n,8))
def issq(x): return x>0 and math.isqrt(x)**2==x
M={k:t*(1+F[2*k]**2)*(v*v+F[2*k]**2)+F[2*k]**2 for k in range(0,99)}
bad=[(k,l) for k in range(99) for l in range(k+1,99) if issq(M[k]*M[l])]+[k for k in range(1,99) if issq(t*M[k]) or issq(C*M[k])]
print('class failures',bad)
