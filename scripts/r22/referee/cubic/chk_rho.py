import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys,math
sys.path.insert(0,(_R + '/scripts/r18/cubic'))
from family import data,coeffs,Dval
import cypari2; pari=cypari2.Pari()
for m,s in ((17,4),(23,4),(29,2),(35,4)):
    d=data(m); v,u=d['v'],d['u']; j=(v+1)//2+v*s
    cf,n1,n=coeffs(d,j); f=pari(f'{cf[0]}*x^3+({cf[1]})*x^2+({cf[2]})*x+({cf[3]})')
    lc=cf[0]
    N=lambda h: pari.polresultant(f,h)/pari(lc)**pari.poldegree(h)  # N(h(psi)) = Res(f,h)/lc^deg h
    Nzeta=N(pari(f'{u}+{v}*x')); Npm1=N(pari('x-1')); Neta=N(pari('1+x-x^2'))
    NdG=abs(Neta/(Nzeta*Npm1)**2)
    D=abs(Dval(d,j)); fd=abs(pari.poldisc(f))
    rho=math.log(D)+1.5*math.log(5)-0.5*float(pari.log(NdG))
    print(m, 'den',pari.denominator(NdG), 'rho=%.2f'%rho, 'bound=%.1f'%(rho/math.log((1+5**.5)/2)+1), 'D==disc(f)?',D==fd)
