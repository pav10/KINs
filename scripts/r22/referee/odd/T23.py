import random
def matP(P):
    p,q,r,s=1,0,0,1
    for x in P: p,q,r,s=p*x+q,p,r*x+s,r
    return p,q,r,s
def mul(u,v,a,c): x1,z1=u; x2,z2=v; return (x1*x2+c*c*z1*z2, x1*z2+x2*z1+a*z1*z2)
bad=0;n=0
for _ in range(400):
    c=random.randint(1,5); b=random.randint(1,6); a=b*c*c
    W=[random.randint(1,9) for _ in range(random.choice([0,1,2,3]))]; X=[random.randint(a+1,a+40)]+W+W[::-1]
    X=X+[X[0]]
    Y=matP([b]+X)  # psi = M_b M_X on (z,x)
    psi=lambda u:(Y[2]*u[1]+Y[3]*u[0], Y[0]*u[1]+Y[1]*u[0])  # u=(x,z): (z,x)->Y(z,x); return (x',z')
    for r in range(5):
        L=[b]+[a,b]*r; ML=matP(L); tr=(1,0)
        for _ in range(r+1): tr=mul(tr,(1,b),a,c)
        if (ML[0],ML[2])!=(tr[1],tr[0]): bad+=1   # M_L e1 = (z,x) of tau^{r+1}
        h,g,_,h2=matP(L[::-1]+X+L); v=psi(tr)
        for _ in range(r): v=mul(v,(1,b),a,c)
        if v!=(g,h): bad+=1
        n+=1
print('checks',n,'violations',bad)
