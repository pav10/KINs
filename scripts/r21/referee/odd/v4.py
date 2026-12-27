from fractions import Fraction as Fr
al,be=83619,16652; Dl=4*al
U=(Fr(-32341970),Fr(-335533,6))
def mul(p,q): return (p[0]*q[0]+Dl*p[1]*q[1], p[0]*q[1]+p[1]*q[0])
print('normU',U[0]**2-Dl*U[1]**2)
for b in [(Fr(1930),Fr(-10,3)),(Fr(-1930),Fr(-10,3))]:
  for sgn in (1,-1):
    v=(sgn*b[0],b[1])
    for it in range(3):
        print(b,sgn,it,v, v[0].denominator, v[1].denominator)
        v=mul(v,U)
