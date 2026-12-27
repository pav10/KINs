import cypari2; pari=cypari2.Pari(); pari.allocatemem(2*10**9)
# symbolic disc in t, u, v ; reduce mod Cassini: replace via u^2 = v^2 - u v - 1? (u^2+uv-v^2=-1)
f=pari('(x^2-x-1)*(v^2*x^3-(u^2+v*t)*x^2+(u^2-u*t)*x-1)+x')
D=pari.poldisc(f,'x')
# reduce u-degree using u^2 = v^2 - u*v - 1
Dr=pari.lift(pari.Mod(D, pari('u^2+u*v-v^2+1')).subst('u','u'))
print(pari.poldegree(D,'t'))
Dr=pari('(D)->lift(Mod(D,u^2+u*v-v^2+1))')(pari.substpol(D,'u','u'))
print(pari.factor(D))
