"""Discover a proof tree using floating point LPs. No trust in these LPs is required."""
from pathlib import Path
from itertools import product, combinations_with_replacement
from functools import lru_cache
import numpy as np
import scipy
from scipy.optimize import linprog
import json
out=Path(__file__).resolve().parents[1]/'results'
b=.4879; mu=.0531; g=2.62632
z=np.exp(2j*np.pi*np.arange(10)[:,None]*np.array([2,3])/10)
X=np.column_stack([z[:,0].real,z[:,0].imag,z[:,1].real,z[:,1].imag])
Y=((1+b-g*mu)*X-np.roll(X,-1,axis=0)-b*np.roll(X,1,axis=0))/(g*(1-mu))
E=np.array([np.outer(u,v) for i,u in enumerate(np.eye(4)) for v in np.eye(4)[i:]])
E=np.array([e if e.trace() else e+e.T for e in E])
I=np.eye(10)
A=np.array([np.r_[(X[i]-Y[i])@E@(Y[j]-Y[i]),I[i]-I[j]] for i in range(10) for j in range(10) if i!=j])
T=np.r_[E.trace(axis1=1,axis2=2),np.zeros(10)]
certs=[]; index={}
@lru_cache(None)
def solve(a,b):
 c=np.r_[(np.array(a)/512)@E@(np.array(b)/512),np.zeros(10)]
 res=linprog(c,A,np.zeros(90),[T],[1],bounds=(None,None))
 assert res.success
 w=np.rint(-res.ineqlin.marginals*10**12).astype(int)
 return res.fun,[[i,int(x)] for i,x in enumerate(w) if x]
def split(p,depth):
 assert depth<=9
 edges=[];bad=[]
 for i,j in combinations_with_replacement(range(4),2):
  key=tuple(sorted((p[i],p[j])))
  val,w=solve(*key)
  if val<.0001:bad.append((val,i,j))
  edges.append(key)
 if not bad:
  for k in edges:
   if k not in index:
    index[k]=len(certs);certs.append(solve(*k)[1])
  return [index[k] for k in edges]
 _,i,j=min(bad)
 assert i!=j
 mid=tuple((a+b)//2 for a,b in zip(p[i],p[j]))
 children=[]
 for k in (i,j):
  q=p.copy();q[k]=mid;children.append(split(q,depth+1))
 return [i,j,*children]
trees=[split(list(map(tuple,np.diag([512,*s]))),0) for s in product([-512,512],repeat=3)]
(out/'proof.json').write_text(json.dumps([trees,certs],separators=(',',':')),encoding='utf8')
print('numpy',np.__version__,'scipy',scipy.__version__,'LPs',solve.cache_info().misses,'certificates',len(certs))
