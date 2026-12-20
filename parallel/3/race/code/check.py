"""Independent integer renewal bounds, full uncompressed pair check, figures."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations
from functools import lru_cache
import csv
import sympy as S
from race import OUT,key,x,flip,signature
def poly(s): return S.Poly.from_list(list(map(int,s.split()))[::-1],x,domain='ZZ')
records={}
with (OUT/'classes.csv').open() as f:
    for r in csv.DictReader(f):
        a,b=r['A'],r['B']
        records[key(a,b)]=a,b,poly(r['P_ascending']),poly(r['Q_ascending']),int(r['size'])
def value(a,b,t):
    u,v,P,Q,_=records[key(a,b)]
    for m,n,y in [(u,v,t),(flip(u),flip(v),1/t)]:
        for h,k,s in [(m,n,1),(n,m,-1)]:
            if signature(h)==signature(a) and signature(k)==signature(b):
                def ev(p):
                    z=F(0)
                    for c in p.all_coeffs(): z=z*y+int(c)
                    return z
                return s*ev(P)/ev(Q)
    raise ValueError()
# First hit counts scaled by d**n, using occurrence = first occurrence * renewal.
@lru_cache(None)
def dist(a,h,d,T):
    def weight(w): return h**w.count('H')*(d-h)**w.count('T')
    m=len(a)
    ov=[(k,weight(a[-k:])) for k in range(1,m) if a[k:]==a[:-k]]
    S=[1]
    f=[0]
    for n in range(1,T+1):
        z=0 if n<m else weight(a)*S[n-m]-sum(f[n-k]*w for k,w in ov)
        f.append(z)
        S.append(d*S[-1]-z)
        assert z>=0 and S[-1]>=0
    return S,f
def check(T=1024):
    words=[''.join(w) for m in range(1,5) for w in product('HT',repeat=m)]
    seen={k:0 for k in records}
    widest=F(0)
    for a,b in combinations(words,2):
        seen[key(a,b)]+=1
        for h,d in [(1,3),(1,2),(2,3)]:
            A,f=dist(a,h,d,T)
            B,g=dist(b,h,d,T)
            v=0
            for n in range(1,T+1):
                v=d*d*v+f[n]*B[n]-g[n]*A[n]
            scale=d**(2*T)
            radius=F(A[T]*B[T],scale)
            widest=max(widest,radius)
            assert abs(F(v,scale)-value(a,b,F(h,d-h)))<=radius
    assert all(records[k][-1]==n for k,n in seen.items())
    print('Renewal bounds passed:',sum(seen.values())*3,'max half-width',float(widest))
def curve(a,b,name):
    u,v,P,Q,_=records[key(a,b)]
    assert (u,v)==(a,b)
    der=P.diff()*Q-P*Q.diff()
    print(a,b,'derivative positive-root intervals in p')
    for (lo,hi),mult in der.intervals(eps=S.Rational(1,10**9),inf=0):
        if hi>0:
            print(lo/(1+lo),hi/(1+hi),'multiplicity',mult,'approx',float(lo/(1+lo)))
    pts=[]
    for i in range(1,400):
        t=F(i,400-i)
        z=(1+value(a,b,t))/2
        pts.append((i/400,float(z)))
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['p','W']);w.writerows(pts)
    y0,y1=(.47,.53) if name=='equal' else (.72,1)
    def X(t):return 85+666*t
    def Y(z):return 315-245*(z-y0)/(y1-y0)
    lines=['<svg xmlns="http://www.w3.org/2000/svg" width="800" height="385" viewBox="0 0 800 385"><rect width="800" height="385" fill="#faf9f6"/><g font-family="sans-serif" fill="#142f3a"><text x="42" y="37" font-size="22" font-weight="bold">'+a+' vs '+b+'   /   W(p)</text>']
    for j in range(5):
        z=y0+(y1-y0)*j/4
        lines.append(f'<path d="M85 {Y(z)}H751" stroke="#ccd4d5"/><text x="24" y="{Y(z)+5}">{z:.3f}</text><text x="{X(j/4)-14}" y="342">{j/4:.2f}</text>')
    lines.append('<text x="340" y="373">p = Pr(H)</text><polyline fill="none" stroke="#007567" stroke-width="3" points="'+' '.join(f'{X(t):.2f},{Y(z):.3f}' for t,z in pts)+'"/></g></svg>')
    (OUT/(name+'.svg')).write_text('\n'.join(lines))
    print('range on grid',min(pts,key=lambda p:p[1]),max(pts,key=lambda p:p[1]))
    for y in [F(1,20),F(1,4),F(1,3),F(1,2)]: print(y,(1+value(a,b,y/(1-y)))/2)
if __name__=='__main__':
    check()
    curve('HT','HHTT','unequal')
    curve('HTTH','THHT','equal')
    print('PASS')
