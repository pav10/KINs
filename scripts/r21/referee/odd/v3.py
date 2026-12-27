import os as _os; _R = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../../..'))
import sys; sys.set_int_max_str_digits(0)
sys.path.insert(0,(_R + '/scripts/r16/odd'))
import pellsolve
from fractions import Fraction as Fr
pari=pellsolve.pari
al,be=83619,16652; ga=829; N0=be*be-4*al*ga; Dl=4*al
sols=pari(f'my(K=bnfinit(x^2-{Dl},1)); [ [polcoef(lift(s),0), polcoef(lift(s),1)] | s<-bnfisintnorm(K,{N0})]')
fu=pari(f'my(K=bnfinit(x^2-{Dl},1)); lift(K.fu[1])')
print(sols); print(fu)
