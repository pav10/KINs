import mpmath as mp
mp.mp.dps=300
lam=(1+mp.sqrt(5))/2
F={-1:1,0:0}
for k in range(1,900): F[k]=F[k-1]+F[k-2]
minW=10**9; worst=None
for k in range(1,80):
    for l in range(0,k):
        W=F[2*l]**2*F[2*k+1]*lam**(-2*l-1)-F[2*k]**2*F[2*l+1]*lam**(-2*k-1)
        q=lam**(2*k-2*l)
        if abs(W)<minW: minW=abs(W); worst=(k,l)
        x=lam**(2*k); y=lam**(2*l)
        Phi=(y/x-x/y)*(2+lam**-2)+x/y**3-y/x**3+lam**-2*(x*x-y*y)/(x**3*y**3)
        assert abs(5*mp.sqrt(5)*W-Phi)<mp.mpf(10)**-30*abs(Phi), (k,l)
        assert abs(Phi)>=0.88*q
print('min |W| over 0<=l<k<80:',mp.nstr(minW,8),'at',worst)
# exact nonvanishing of P(k,l) for 0<=l<k<=K, F_{2K+1}^5 < v^2/10, odd m up to 401
zero=[]
for m in range(5,402,2):
    v,u=F[m],F[m-1]
    K=0
    while F[2*(K+1)+1]**5*10<v*v: K+=1
    al=lambda k:F[2*k+1]*(v*v+F[2*k]**2); be=lambda k:F[2*k+1]*u*v+F[2*k]**3
    for k in range(0,K+1):
        for l in range(0,k):
            if al(k)*be(l)-al(l)*be(k)==0: zero.append((m,k,l))
print('proportional pairs within Prop C(ii) range, m<=401:',zero)
# where do proportional pairs occur in the full run range (both signs), m<=101
pp=[]
for m in range(5,102,2):
    v,u=F[m],F[m-1]
    al=lambda k:F[2*k+1]*(v*v+F[2*k]**2); be=lambda k:F[2*k+1]*u*v+F[2*k]**3
    for k in range(0,(m+1)//2):
        for l in range(0,k):
            if al(k)*be(l)-al(l)*be(k)==0: pp.append((m,k,l))
print('proportional pairs 0<=l<k<=(m-1)/2:',pp[:20])
