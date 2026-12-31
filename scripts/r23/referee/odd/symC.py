import sympy as sp
l,e,S=sp.symbols('l e S',positive=True)
for sg in (1,-1):
    Nl=sg*l*S/e; m=-(2*l**2+e)/e; Na=4*Nl; k4=2*Na-4*m
    sub={S**2:l**2+e}
    d1=sp.expand(k4-4*Na-4*(S-sg*l)**2/e).subs(S**2,l**2+e); d2=sp.expand(k4-4*(S+sg*l)**2/e).subs(S**2,l**2+e)
    print('sign',sg,sp.simplify(d1),sp.simplify(d2))
