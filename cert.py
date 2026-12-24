from mpmath import iv
from sympy import primerange,kronecker_symbol
from math import isqrt
from functools import lru_cache
iv.dps=45
I=iv.mpf;L=iv.ln;E=iv.exp;S=iv.sqrt
P=list(primerange(2,1201));N=50;a=(1,1,1,-3,1);N0=2_000_000
@lru_cache(None)
def ap(p):
 a1,a2,a3,a4,a6=a
 if p==2:return p-sum((y*y+a1*x*y+a3*y-x*x*x-a2*x*x-a4*x-a6)%p==0 for x in range(p) for y in range(p))
 squares={i*i%p for i in range(1,(p+1)//2)}
 return -sum(0 if not (r:=((a1*x+a3)**2+4*(x**3+a2*x*x+a4*x+a6))%p) else 1 if r in squares else -1 for x in range(p))
assert [ap(p) for p in [2,3,7,11,13]]==[1,-1,-2,-3,4]
@lru_cache(None)
def pp(D,p,k):
 if k==0:return 1
 if N%(p*p)==0 or D%p==0:return 0
 t=ap(p)*int(kronecker_symbol(D,p))
 if N%p==0:return t**k
 if k==1:return t
 return t*pp(D,p,k-1)-p*pp(D,p,k-2)
def central(D):
 q=25*D*D;B=8*(isqrt(q)+1)
 spf=list(range(B+1))
 for p in range(2,isqrt(B)+1):
  if spf[p]==p:
   for j in range(p*p,B+1,p):spf[j]=min(spf[j],p)
 A=[0]*(B+1);A[1]=1
 for n in range(2,B+1):
  p=spf[n];m=n;k=0
  while m%p==0:m//=p;k+=1
  A[n]=A[m]*pp(D,p,k)
 kap=2*iv.pi/S(q);r=E(-kap)
 fq=sum(I(A[n])*E(-kap*n) for n in range(1,B+1))
 fq+=I([-1,1])*2*E(-kap*(B+1))*((B+1)/(1-r)+r/(1-r)**2)
 if D != -8: assert fq.a>0 or fq.b<0  # root sign at -8 from Wang Lemma 6.6
 lc=2*sum(I(A[n])/n*E(-kap*n) for n in range(1,B+1))
 lc+=I([-1,1])*4*E(-kap*(B+1))/(1-r)
 assert lc.a>0
 print('Fricke sign +, L',D,lc)
 return lc
for t,b in [(2,I('.5')),(22,I('1.5')),(42,I(2)),(62,I(1))]:
 lc=central(-4*t);d=b/(S(S(t))*S(lc));assert d.b<I('.375');print('Waldspurger constant',t,d)
@lru_cache(None)
def tracepow(p,k):
 if N%(p*p)==0:return 0
 t=ap(p)
 if N%p==0:return t**k
 if k==0:return 2
 if k==1:return t
 return t*tracepow(p,k-1)-p*tracepow(p,k-2)
def affine(x,y):
 lx,ly=L(x),L(y)
 ab=(1/ly+2/(S(y)*ly**2))/(1-2/(S(y)*ly)-2/ly)
 assert ab.a>0
 qeA=3/(4*lx);qdA=1/(4*ly)-ab/4
 C=qeA*L(400/(4*iv.pi**2))+3*L(2)/(4*lx)+3/(2*lx**2)+8*E(-I(1)/2)/(S(x)*lx**2)
 C-=2*(qdA*L(4/(4*iv.pi**2))+L(4)/(4*ly)-iv.euler/(2*ly)+ab*(-iv.pi**2/(24*ly)-L(4)/4+iv.euler/2))
 B=2*qeA-2*qdA; C=C/2+L(I('.375'));B=B/2
 for p in P:
  if p>max(x,y):break
  lp=L(p);z=p;k=1;odd=I(0);even=I(0)
  while z<=max(x,y):
   U=I(tracepow(p,k))/(k*z*E(L(z)/(2*lx)))*(1-L(z)/lx) if z<=x else I(0)
   V=-2*(I(1)/k+ab*lp)/z*(1-L(z)/ly) if z<=y else I(0)
   if k%2:odd+=U+V
   else:even+=U+V
   z*=p;k+=1
  C+= I(0) if p==2 else (even-odd)/2 if p==5 else max(I(0).b,((even+odd)/2).b,((even-odd)/2).b)
 return C,B
C,B=affine(800,1200)
F=C+L(iv.pi/I(1.5))+(B-I(1)/4)*L(N0)
assert B.b<I(1)/4 and F.b<0
print('log |b|/(.75h) at 2e6',F,'power',B)
# Separate class-number lower bound, using the same odd primitive Dirichlet GRH bound.
y=1200;ly=L(y);ab=(1/ly+2/(S(y)*ly**2))/(1-2/(S(y)*ly)-2/ly);A=1/(4*ly)-ab/4
C=A*L(4/(4*iv.pi**2))+L(4)/(4*ly)-iv.euler/(2*ly)+ab*(-iv.pi**2/(24*ly)-L(4)/4+iv.euler/2)
for p in P:
 lp=L(p);z=p;k=1;odd=I(0);even=I(0)
 while z<=y:
  v=(I(1)/k+ab*lp)/z*(1-L(z)/ly)
  if k%2:odd+=v
  else:even+=v
  z*=p;k+=1
 C+=I(0) if p==2 else (even-odd) if p==5 else min(I(0).a,(even+odd).a,(even-odd).a)
low=E(C+A*L(N0));rf=(I(24)/5)*S(N0)/iv.pi*low*(1-E(F.b))
assert (I('.5')+A).a>0 and rf.a>16
print('rf lower',rf,'class exponent',I('.5')+A)
