import sys; sys.path.insert(0,'.')
from cert import run
# D = 519878: (b,c)=(1,6), a=36, U=38, r=1, S=[[2,3],[3,4]]
b,c,U,r=1,6,38,1; a=b*c*c
P=[U,b]+[a,b]*r+[U]
from cert import continuants
h,g,_,h2=continuants(P); dU=U*U-a*U-c*c
t=(h-2*U+a)//dU; assert (h-2*U+a)%dU==0
print("P",P,"h",h,"t",t)
print(run(P,t,1,c,[[2,3],[3,4]],"519878"))
