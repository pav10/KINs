from sympy import *
a,x=symbols('a x')
f=x**3-a*x**2-(a+3)*x-1
fp=diff(f,x)
# trace via power sums / companion matrix: Tr(h(rho)/f'(rho)) = sum over roots; use Euler: sum h(r)/f'(r) = coeff via residues
# compute Tr(delta*rho^k) symbolically using companion matrix & resultant-free method:
C=Matrix([[0,0,1],[1,0,a+3],[0,1,a]])  # multiplication by rho on basis 1,rho,rho^2
I3=eye(3)
def mat(poly):
    p=Poly(expand(poly),x); M=zeros(3)
    for (k,),c in p.terms(): M+=c*C**k
    return M
g=x**2-a*x-a-2
Mg=mat(g); Mfp=mat(fp)
Md=simplify(Mfp.inv()*Mg)
for k in range(3):
    print(k, simplify((Md*C**k).trace()))
# delta in O^vee: Tr(delta*rho^k) integers for k=0..2 => yes (above). dets:
def co(e):
    r=rem(Poly(expand(e),x),Poly(f,x)); return [expand(r.coeff_monomial(x**k)) for k in range(3)]
inv_r1=co(-x**2+(a+1)*x+2); print("check 1/(rho+1):",co((x+1)*(-x**2+(a+1)*x+2)))
print("check 1/rho:",co(x*(x**2-a*x-(a+3))))
e1=x**2; e2=(x+1)**2; e1e2i=expand(e1*(-x**2+(a+1)*x+2)**2)
print("eta1/eta2 =",co(e1e2i))
D=lambda *L: factor(Matrix([co(e) for e in L]).det())
print("det U",D(1,e1,e2)," det D",D(e1,e1*e2,e2)," det D'",D(e1e2i,e1,1))
print("T1 D' vertices",[co(e)[0]+co(e)[2] for e in (e1e2i,e1,1)])
v=co(e1e2i); E=[[v[i]-co(1)[i] for i in range(3)],[co(e1)[i]-co(1)[i] for i in range(3)],[v[i]-co(e1)[i] for i in range(3)]]
print("edges",E,[factor(gcd_list(e)) for e in E])
