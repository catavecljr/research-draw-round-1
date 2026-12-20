"""Exact enumeration of ordered positive additive two-agent profiles."""
from itertools import product
from fractions import Fraction as Q
from collections import defaultdict
from pathlib import Path
import csv, sys
OUT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True,parents=True)

def sums(v):
    a=[0]
    for x in v:
        a += [y+x for y in a]
    return a

def poly(u,S,m,D,r):
    T=m+r*(D-1)
    return T*T*u*u-T*(T-D)*u*S-m*D*S*S

def check(u,S,m,D):
    # At least one positive root <= u/S iff the maximum polynomial is nonnegative.
    return max(poly(u,S,m,D,r) for r in range(1,m+1))

def scan(n,h):
    profiles=list(product(range(1,h+1),repeat=n))
    full=(1<<n)-1
    rows=[sums(v) for v in profiles]
    groups=defaultdict(lambda:[0,0,None,None])
    total=tied=optima=0
    for a,va in zip(profiles,rows):
        info={}
        for mask in range(1,full):
            other=[a[g] for g in range(n) if not mask>>g&1]
            if len(other)<2: continue
            u=va[mask]; S=sum(other)-min(other); m=len(other)-1
            d=Q(max(other),min(other))
            info[mask]=(m,d,u,S,check(u,S,m,d))
        for b,vb in zip(profiles,rows):
            scores=[va[k]*vb[full^k] for k in range(full+1)]
            best=max(scores)
            total+=1
            tied+=scores.count(best)>1
            for k,val in enumerate(scores):
                if val!=best: continue
                optima+=1
                if k not in info:continue
                m,d,u,S,gap=info[k]
                assert gap>=0 and d*u*u>=S*S,(a,b,k)
                record=groups[m,d]
                record[0]+=1
                record[1]+=gap==0
                if record[2] is None or u*record[2].denominator<record[2].numerator*S:
                    record[2:]=[Q(u,S),f'{a} / {b} / {k}']
    print(f'n={n} h={h} ordered_profiles={total} tied_profiles={tied} maximizers={optima} tested_pairs={sum(r[0] for r in groups.values())} equalities={sum(r[1] for r in groups.values())}')
    return [[n,h,m,d,*r] for (m,d),r in sorted(groups.items())]

def tight(t):
    a=(t,t*t,1); b=(1,t*t,t)
    va,vb=sums(a),sums(b)
    vals=[va[k]*vb[k^7] for k in range(8)]
    assert vals[1]==max(vals) and check(t,t*t,1,t*t)==0
    return [t,*vals]
def local(m,U,r):
    # Rational parametrization of the local equality family. Check every division.
    D=U*(U-m+r)/((r-1)*U+m)
    v=[D]*r+[Q(1)]*(m+1-r)
    q=[x/(U+x) for x in v]
    eps=U*min(q)/(2*sum(v))
    S=sum(v)-1
    assert sum(q)==1 and poly(U,S,m,D,r)==0 and check(U,S,m,D)>=0
    va,vb=sums([U]+v),sums([eps]+q)
    full=len(va)-1
    vals=[va[k]*vb[full^k] for k in range(full+1)]
    assert vals[1]==max(vals)==U
    return [m,U,D,eps,U/S,len(vals),vals.count(U),r,check(U,S,m,D)==0,poly(U,S,m,D,1)<0]

def chart():
    # Visualization only. All certificates above use rational arithmetic.
    from math import sqrt
    vals=[]
    for i in range(451):
        d=1+i/50
        roots=[]
        for r in range(1,5):
            T=4+r*(d-1)
            roots.append((T-d+sqrt((T-d)**2+16*d))/(2*T))
        vals.append([d,*roots,min(roots),1+roots.index(min(roots))])
    assert [vals[i][-1] for i in (50,100,150,350)]==[4,3,2,1]
    save('branches.csv',['D','r1','r2','r3','r4','alpha','argmin'],vals)
    svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 495" width="900" height="495">',
         '<rect width="900" height="495" fill="#fafafa"/><g fill="#142c3b" font-family="Arial,sans-serif">',
         '<text x="52" y="39" font-size="23" font-weight="bold">Sharp EFX guarantee for a five-item bundle</text>',
         '<text x="52" y="68" font-size="15">The thick line follows the lowest branch. Each r counts high-value items.</text>']
    x=lambda d:75+85*(d-1)
    y=lambda a:422-740*(a-0.6)
    for i in range(5):
        a=0.6+0.1*i
        svg.append(f'<path d="M75 {y(a)}H840" stroke="#d2dade"/><text x="33" y="{y(a)+5}">{a:.1f}</text>')
    for d in range(1,11):
        svg.append(f'<text x="{x(d)}" y="446" text-anchor="middle">{d}</text>')
    for r,color in enumerate(['#b74712','#285ca3','#18876e','#87488b'],1):
        svg.append(f'<text x="{75+185*(r-1)}" y="105" font-weight="bold" fill="{color}">r = {r}</text>')
        pts=' '.join(f'{x(v[0]):.2f},{y(v[r]):.3f}' for v in vals)
        svg.append(f'<polyline points="{pts}" stroke="{color}" stroke-width="1.9" fill="none"/>')
        for a,b in zip(vals,vals[1:]):
            if b[-1]==r:
                svg.append(f'<path d="M{x(a[0]):.2f} {y(a[5]):.3f} L{x(b[0]):.2f} {y(b[5]):.3f}" stroke="{color}" stroke-width="5" stroke-linecap="round"/>')
    svg.append('<text x="458" y="478" text-anchor="middle">Largest / smallest value D</text></g></svg>')
    (OUT/'branches.svg').write_text('\n'.join(svg),encoding='utf-8')

def save(name,header,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)

if __name__=='__main__':
    data=[]
    for n,h in [(3,8),(4,5),(5,4),(6,3)]:
        data+=scan(n,h)
    save('profiles.csv',['goods','cap','m','D','tested','equal','min_ratio','witness_a_b_mask'],data)
    save('sharp.csv',['t',*['product_mask_'+str(k) for k in range(8)]],[tight(t) for t in [Q(1),Q(11,10),Q(3,2),Q(2),Q(3),Q(10),Q(100)]])
    print('PASS exact fixed-size polynomial and global bound, all ties retained; 7 sharp witnesses')
    local_rows=[local(m,Q(m)+d,r) for m in range(1,10) for r in range(1,m+1) for d in [Q(0),Q(1,3),Q(1),Q(5),Q(17,2)]]
    save('local.csv',['m','U','D','eps','ratio','allocations','ties','r','sharp','beats_r1'],local_rows)
    print('PASS',len(local_rows),'local profiles;',sum(r[5] for r in local_rows),'divisions;',sum(r[8] for r in local_rows),'sharp;',sum(r[9] for r in local_rows),'beat r=1')
    chart()
