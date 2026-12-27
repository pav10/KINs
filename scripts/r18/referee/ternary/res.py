from sympy import *
k,q,t,u=symbols('k q t u')
X=lambda t: expand(k**2*q*t + k*q**2*t - k*q*t**2 + 2*k*t + q*t - t**2 + 1)
P=k**2+q*k+1; R=expand(((k**2*q**2 + k*q**3 + 4*k*q + q**2 + 4))/4)
print("Res(X_t,X_u) =",factor(resultant(X(t),X(u),k)))
print("Res(X_t,P) =",factor(resultant(X(t),P,k)))
print("Res(X_t,R) =",factor(resultant(X(t),R,k)))
print("disc X_t =",factor(discriminant(X(t),k)))
print("Res(P,R) =",factor(resultant(P,R,k)))
