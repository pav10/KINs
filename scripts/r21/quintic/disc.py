import sympy as sp
x,b,c,u,v=sp.symbols('x beta c u v')
B=v*b*x**3+(1+b*u+v*c)*x**2+(v**2-1+u*c)*x-1
f=sp.expand((x**2-x-1)*B+x)
# check F(-u,v)=v mod Cassini
F=sp.expand(v**5*f.subs(x,-u/v))
print(sp.rem(sp.expand(F-v),u**2+u*v-v**2+1,u))
D=sp.discriminant(f,x)
D=sp.rem(sp.expand(D),u**2+u*v-v**2+1,u)
print(sp.factor(D))
