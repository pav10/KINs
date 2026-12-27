import cypari2; pari=cypari2.Pari()
al,be,k,Y=83619,16652,426,123215; X=2*al*k+be; Dl=4*al
print(X, X*X-Dl*Y*Y)
print(pari(f'my(K=bnfinit(x^2-{Dl},1)); [lift(s) | s<-bnfisintnorm(K,8500)]'))
print(pari(f'my(K=bnfinit(x^2-{Dl},1)); [lift(K.fu[1]), norm(K.fu[1])]'))
print(pari(f'my(K=bnfinit(x^2-{Dl},1)); u=Mod(lift(K.fu[1]),x^2-{Dl}); v=Mod({X}+{Y}*x,x^2-{Dl}); w=v; for(i=-40,40, z=v*u^i; if(abs(polcoef(lift(z),1))<10^6, print(i," ",lift(z))))'))
