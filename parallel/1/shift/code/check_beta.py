"""Independent second moment via Beta Gini mean difference. Standard library."""
from math import comb,pi,sqrt
from fractions import Fraction as F
from pathlib import Path
import json
if not __debug__:raise RuntimeError('assertions required')
out=Path(__file__).resolve().parents[1]/'results'
def variance(N,a):
 p=F(N-a,N)
 inv_B=a*comb(N-1,a)
 inv_B2=2*a*comb(2*N-1,2*a)
 return p*(1-p)-F(2*inv_B**2,N*inv_B2)
cnt=0
for r in json.loads((out/'grid.json').read_text()):
 if r['case']!='linear':continue
 N=r['n']+1;a=r['k'];p=F(N-a,N);v=variance(N,a)
 assert 0<=F(r['lower'])-p and (F(r['lower'])-p)**2<=F(r['rho'])*v<=(F(r['upper'])-p)**2
 cnt+=1
assert cnt==20
print('independent Beta checks:',cnt)
rows=[]
for a10 in (5,8,9):
 p=F(10-a10,10);rho=F(1,10)
 for N in (10,100,1000,10000):
  v=variance(N,a10*N//10)
  assert rho*p*p<=v
  gap=sqrt(N)*sqrt(rho)*float(p*(1-p)-v)/(sqrt(p*(1-p))+sqrt(v))
  rows.append(dict(p=float(p),n=N-1,scaled_gap=gap,limit=sqrt(rho)/(2*sqrt(pi))))
 print('p=',float(p),'last scaled gap=',gap,'limit=',rows[-1]['limit'])
(out/'limit.json').write_text(json.dumps(rows,indent=2),encoding='utf8')
