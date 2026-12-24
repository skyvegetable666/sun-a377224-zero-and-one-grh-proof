from math import isqrt
from sympy import factorint,kronecker_symbol
from functools import lru_cache
a=(1,1,1,-3,1)
@lru_cache(None)
def ap(p):
 a1,a2,a3,a4,a6=a
 sq={i*i%p for i in range(1,(p+1)//2)}
 return -sum(0 if not (r:=((a1*x+a3)**2+4*(x**3+a2*x*x+a4*x+a6))%p) else 1 if r in sq else -1 for x in range(p))
@lru_cache(None)
def gp(p,e):
 if e==0:return 1
 if e==1:return ap(p)
 return ap(p)*gp(p,e-1)-p*gp(p,e-2)
def factors(p,e,chi):
 A=p**e+(1-chi)*sum(p**i for i in range(e))
 B=gp(p,e)-chi*gp(p,e-1)
 return A,B
for p in [3,7,11,13,17,19,23]:
 for e in range(1,11):
  for chi in [-1,0,1]:
   A,B=factors(p,e,chi)
   assert abs(B)**4*p**e<=A**4,(p,e,chi,A,B)
print('prime-power ratio certificate passed')
def isqrt_cong(s,k,r0,rf):
 A=B=1
 for p,e in factorint(k).items():
  p,e=int(p),int(e); a,b=factors(p,e,int(kronecker_symbol(-s,p)));A*=a;B*=b
 numerator=r0*A+(5*rf-r0)*B
 assert numerator%5==0
 return numerator//5
res=[]
for line in open('kernels.txt'):
 s,r0,rf=map(int,line.split())
 for k in range(1,512,2):
  t=s*k*k
  if k%5==0 or t%20!=2:continue
  if (r:=isqrt_cong(s,k,r0,rf))<=16:res.append(((t-2)//20,r,s,k))
print('candidates',sorted(res))
def count(n):
 M=isqrt(2*n)+2
 p=[x*(5*x+1)//2 for x in range(-M,M+1) if x*(5*x+1)//2<=n]
 assert len(p)==len(set(p))
 v=set(p)
 c=0
 for x in p:
  for y in p:
   z=n-2*x-y
   if z>=y and z in v:c+=1
 return c
zeros=[];ones=[]
for n,r,s,k in sorted(res):
 c=count(n)
 print(n,r,c)
 if c==0:zeros.append(n)
 if c==1:ones.append(n)
assert zeros==[1] and ones==[0,2,3,5,7,14,16,19,37,43,58,61,79]
print('exact zero and one lists',zeros,ones)
