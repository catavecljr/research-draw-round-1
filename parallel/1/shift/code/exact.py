"""Rational integration and outward-rounded bounds. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb,isqrt,lcm
from functools import lru_cache
from pathlib import Path
import json
out=Path(__file__).resolve().parents[1]/'results'
if not __debug__:raise RuntimeError('assertions required')
def sqrtbox(x):
 s=10**22
 k=isqrt(x.numerator*s*s//x.denominator)
 return F(k,s),F(k+1,s)
def poly(v,t):
 a,b=t.numerator,t.denominator
 z=v[-1];p=b
 for c in reversed(v[:-1]):
  z=z*a+c*p;p*=b
 return F(z,p//b)
def integral(v):
 d=lcm(*range(1,len(v)+1))
 w=[0]+[a*(d//i) for i,a in enumerate(v,1)]
 total=sum(w)
 return lambda t:(total-poly(w,t))/d
@lru_cache(None)
def make(n,k):
 # H'=k*C(n,k)*u^(k-1)*(1-u)^(n-k)
 v=[0]*k+[(-1)**j*comb(n,k+j)*comb(k+j-1,k-1) for j in range(n-k+1)]
 vv=[0]*(2*n+1)
 for i in range(k,n+1):
  for j in range(k,n+1):vv[i+j]+=v[i]*v[j]
 J=integral(v);K=integral(vv)
 p=J(F(0));var=K(F(0))-p*p
 assert p==F(n+1-k,n+1) and var>0
 assert poly(v,F(1,2))==F(sum(comb(n,j) for j in range(k,n+1)),2**n)
 # Separate check by integrating the product of two Bernstein expansions.
 assert K(F(0))==sum(F(comb(n,i)*comb(n,j),(2*n+1)*comb(2*n,i+j)) for i in range(k,n+1) for j in range(k,n+1))
 def stats(t):
  c=poly(v,t);a=J(t)-c*(1-t);b=K(t)-2*c*J(t)+c*c*(1-t)
  assert a>0 and b>0
  return c,a,b
 return p,var,stats
def solve(n,k,rho):
 p,var,stats=make(n,k)
 if rho<=var/(p*p):
  l,h=sqrtbox(rho*var)
  return p+l,p+h,F(0),'linear'
 left=F(0);right=F(1)
 for _ in range(55):
  t=(left+right)/2
  c,a,b=stats(t)
  if b<=(1+rho)*a*a:left=t
  else:right=t
 c,a,b=stats(left)
 assert b<=(1+rho)*a*a
 lo=c+b/a; hi=c+sqrtbox((1+rho)*b)[1]
 assert 0<=hi-lo<F(1,10**12) and hi<1
 return lo,hi,left,'clipped'
def dec(x,up=False):
 d=10**13
 i=-((-x*d)//1) if up else (x*d)//1
 return f'{i//d}.{i%d:013d}'
def record(n,k,rho):
 l,h,t,kind=solve(n,k,rho);p=F(n+1-k,n+1)
 baseline=min(F(1),p+sqrtbox(rho*p*(1-p))[1])
 assert h-l<F(1,10**12) and l<=baseline
 return dict(n=n,k=k,rho=str(rho),lower=dec(l),upper=dec(h,True),case=kind,t_feasible=str(t),event_upper=dec(baseline,True))
def chart(rows):
 rows=[r for r in rows if r['rho']=='1/10']
 s=['<svg xmlns="http://www.w3.org/2000/svg" width="740" height="344" viewBox="0 0 740 344"><rect width="100%" height="100%" fill="#f6f8fa"/><g font-family="Arial,sans-serif" fill="#172a3b"><text x="32" y="36" font-size="20" font-weight="bold">Worst miscoverage at 10% nominal risk</text><text x="32" y="61" font-size="14">Pearson divergence budget 0.10   /   one fixed test law</text>']
 for p in range(0,21,5):
  y=284-9*p
  s.append(f'<path d="M75 {y}H705" stroke="#d4dfe6"/><text x="32" y="{y+5}">{p}%</text>')
 for i,r in enumerate(rows):
  x=152+155*i;y=284-900*float(r['lower'])
  s.append(f'<rect x="{x-43}" y="{y}" width="86" height="{284-y}" fill="#126861"/><text x="{x}" y="{y+23}" text-anchor="middle" fill="white">{float(r["lower"]):.2%}</text><text x="{x}" y="309" text-anchor="middle">n = {r["n"]}</text>')
 s.append('<path d="M75 108.62H705" stroke="#a2381c" stroke-width="2" stroke-dasharray="5 4"/><text x="700" y="96" text-anchor="end" fill="#a2381c">Event bound 19.49%</text></g></svg>')
 (out/'risk.svg').write_text(''.join(s),encoding='utf8')
if __name__=='__main__':
 rows=[];design=[]
 for n in [9,19,49,99]:
  k=9*(n+1)//10
  for r in ['0','1/100','1/10','1','4','16']:
   row=record(n,k,F(r));rows.append(row)
   print(n,k,r,row['case'],row['lower'],row['upper'])
  for r in ['1/100','1/10','1']:
   prev=None
   for j in range(k,n+2):
    item=record(n,j,F(r)) if j<=n else {'n':n,'k':j,'rho':r,'case':'infinity','lower':'0','upper':'0'}
    if F(item['upper'])<=F(1,10):break
    assert F(item['lower'])>F(1,10)
    prev=item
   assert prev is not None
   design.append(dict(chosen=item,previous=prev))
   print('design',n,r,j)
 for name,data in [('grid',rows),('design',design)]:
  (out/(name+'.json')).write_text(json.dumps(data,indent=2),encoding='utf8')
 chart(rows)
