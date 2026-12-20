"""Pure integer checker. Run without -O. No LP, trig library or generator import."""
import json
from itertools import product,combinations_with_replacement
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
if not __debug__:raise RuntimeError('assertions required')
out=Path(__file__).resolve().parents[1]/'results'
trees,certs=json.loads((out/'proof.json').read_text(encoding='utf8'))
# cos(pi/5)=(1+sqrt(5))/4, cos(2pi/5)=(sqrt(5)-1)/4.
R=10**14
d=isqrt(5*R*R)
c=(R+d)//4;e=(d-R)//4
s=isqrt(R*R-c*c);h=isqrt(R*R-e*e)
C=[R,c,e,-e,-c,-R,-c,-e,e,c];S=[0,s,h,h,s,0,-s,-h,-h,-s]
X=[[C[2*i%10],S[2*i%10],C[3*i%10],S[3*i%10]] for i in range(10)]
b=F(4879,10000); mu=F(531,10000);g=F(32829,12500)
w=[(1+b-g*mu)/(g*(1-mu)),-1/(g*(1-mu)),-b/(g*(1-mu))]
assert sum(map(abs,w))<2
D=R
for a in w:D*=a.denominator
V=[[x*(D//R) for x in row] for row in X]
Y=[[sum(int(a*(D//R))*X[(i+k)%10][j] for a,k in zip(w,[0,1,-1])) for j in range(4)] for i in range(10)]
# Four-dimensional witness, actual squared radii 137/500 and 363/500.
margins=[]
for i in range(10):
 for j in range(10):
  if i!=j:
   val=sum((V[i][k]-Y[i][k])*(Y[j][k]-Y[i][k])*[137,137,363,363][k] for k in range(4))
   margins.append(F(-val,500*D*D)-F(120*20,R))
assert min(margins)>0
# Each dual certificate checks a bilinear form v'G u. All floors are avoided here.
pairs=[(i,j) for i in range(10) for j in range(10) if i!=j]
H=10**12
cache={};leaves=depth=0; bounds=[]
def edge(u,v,idx):
 key=tuple(sorted((u,v)))
 if key in cache:
  assert cache[key]==idx
  return
 cache[key]=idx
 B=[[a*b*H*D**2 for b in v] for a in u]
 flow=[0]*10; mass=0
 for k,t in certs[idx]:
  assert type(t)==int and t>=0
  i,j=pairs[k];flow[i]+=t;flow[j]-=t;mass+=t
  for a in range(4):
   for b0 in range(4):
    B[a][b0]+=512**2*t*(V[i][a]-Y[i][a])*(Y[j][b0]-Y[i][b0])
 # Gershgorin lower bound for sym(B).
 low=min(2*B[i][i]-sum(abs(B[i][j]+B[j][i]) for j in range(4) if i!=j) for i in range(4))
 base=F(low,2*512**2*H*D**2)-F(100*sum(map(abs,flow)),H)-F(120*20*mass,R*H)
 assert base>0
 bounds.append((base,F(mass,H)))
def walk(p,node,level):
 global leaves,depth
 depth=max(depth,level)
 if len(node)==10:
  leaves+=1
  for (i,j),idx in zip(combinations_with_replacement(range(4),2),node):edge(p[i],p[j],idx)
 else:
  i,j,left,right=node
  assert 0<=i<j<4 and all((a+b)%2==0 for a,b in zip(p[i],p[j]))
  m=tuple((a+b)//2 for a,b in zip(p[i],p[j]))
  for k,child in [(i,left),(j,right)]:
   q=p.copy();q[k]=m;walk(q,child,level+1)
assert len(trees)==8
for sign,tree in zip(product([-512,512],repeat=3),trees):
 p=[tuple(t if i==j else 0 for j in range(4)) for i,t in enumerate([512,*sign])]
 walk(p,tree,0)
eps=F(1,200000)
lb=min(a-120*eps*m for a,m in bounds)
assert lb>F(54,100000) and min(a for a,m in bounds)>F(496,100000)
assert min(margins)>F(1898,10**6)
stats=dict(leaves=leaves,depth=depth,edges=len(cache),four_dim_margin=float(min(margins)),min_base=float(min(a for a,m in bounds)),max_mass=float(max(m for a,m in bounds)),epsilon=str(eps),min_robust=float(lb))
print(json.dumps(stats,indent=2))
(out/'checked.json').write_text(json.dumps(stats,indent=2),encoding='utf8')



