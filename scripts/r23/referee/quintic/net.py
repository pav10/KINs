import cypari2
pari=cypari2.Pari(); pari.allocatemem(2*10**9)
m=13; v,u=233,144
# net: B = x^2+(v^2-1)x-1 + x(vx+u)(b x + c); beta=v, c=-v-t gives B_t
f=pari(f"(x^2-x-1)*(x^2+({v}^2-1)*x-1 + x*({v}*x+{u})*(b*x+c))+x")
chk=pari.subst(pari.subst(f,'b',v),'c',pari(f"-{v}-t"))-pari(f"(x^2-x-1)*({v}^2*x^3-({u}^2+{v}*t)*x^2+({u}^2-{u}*t)*x-1)+x")
print('B_t recovered:', chk==0)
D=pari.poldisc(f,'x')
print('total degree in (b,c):', pari.poldegree(pari.subst(pari.subst(D,'b',pari('s*b')),'c',pari('s*c')),'s'))
F=pari.factor(D)
print('factors:', [(str(pari.poldegree(g,'b'))+'/'+str(pari.poldegree(g,'c')), int(e)) for g,e in zip(F[0],F[1])])
top=pari.polcoef(pari.subst(pari.subst(D,'b',pari('s*b')),'c',pari('s*c')),8,'s')
print('top form factor:', pari.factor(top))
