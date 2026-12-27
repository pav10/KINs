cj(v)=substvec(v,[x],[-x]);
test(D,d0,d1,xs)=
{
  my(K=nfinit(y^2-D), P=x^2+d0+d1*y, rnf=rnfinit(K, P, 1), E=nfinit(rnf), I=0, J, n0=0, g, NI);
  for(i=1,#xs, if(xs[i]==0,next);
     J=rnfidealreltoabs(rnf, rnfidealhnf(rnf, xs[i]), 1);
     I=if(I===0, J, idealadd(E,I,J)));
  for(i=1,#xs, for(j=i,#xs,
     g = if(i==j, rnfeltnorm(rnf, Mod(xs[i],P)), rnfelttrace(rnf, Mod(xs[i]*cj(xs[j]), P)));
     g=lift(g); if(g!=0, n0=if(n0===0, idealhnf(K,g), idealadd(K,n0,g)))));
  NI = idealhnf(K, rnfidealnormrel(rnf, rnfidealabstorel(rnf, I)));
  [NI==n0, n0, NI];
}
