import itertools
R=range(-12,13); found=[]
for b in range(1,5):
  for c in range(1,4):
    a=b*c*c
    for t11,t12,t21,t22 in itertools.product(R,repeat=4):
        if abs(t11*t22-t12*t21)!=1: continue
        Y=[[t11*t11+t21*t21, t11*t12+t21*t22],[t11*t12+t21*t22, t12*t12+t22*t22]]
        if (Y[0][0]-1)%b or Y[0][1]%b or (Y[1][1]-1)%b: continue
        X=[[(Y[0][0]-1)//b, Y[0][1]//b],[Y[0][1]//b,(Y[1][1]-1)//b]]
        T=[[t11,t12],[t21,t22]]
        TXT=[[sum(T[k][i]*X[k][l]*T[l][j] for k in range(2) for l in range(2)) for j in range(2)] for i in range(2)]
        rhs=[[a*(i==j)+(1+a*b)*X[i][j] for j in range(2)] for i in range(2)]
        if TXT==rhs:
            sym = t12==t21
            okform = sym and abs(t11+t22)==b*c and (t11*t22-t12*t21)==-1 and (X==[[c*x for x in r] for r in T] or X==[[-c*x for x in r] for r in T])
            found.append((b,c,T,X,okform))
print(len(found), all(f[4] for f in found)); print(found[:6])
