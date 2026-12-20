"""Integer path counts for point-adjusted F1 under a random ranking."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import factorial, comb
from pathlib import Path
import csv,sys
OUT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results'
OUT.mkdir(exist_ok=True,parents=True)

def paths(N,L,t):
    A=sum(L); B=N-A
    assert L and min(L)>0 and B>=len(L)-1 and 0<t<=1
    sizes=tuple(sorted(set(L)))
    start=tuple(L.count(s) for s in sizes)
    fact=[factorial(i) for i in range(N+1)]
    # key=(normal count, numbers of untouched events); weights=all prefixes, prefixes still below t
    states={(0,start):[1,1]}
    crossing=0
    out=[]
    for k in range(N):
        new=defaultdict(lambda:[0,0])
        for (f,c),(allways,safe) in states.items():
            H=A-sum(s*n for s,n in zip(sizes,c))
            moves=[(B-f,f+1,c),(H-k+f,f,c)]
            for i,(s,n) in enumerate(zip(sizes,c)):
                if n:moves.append((s*n,f,c[:i]+(n-1,)+c[i+1:]))
            assert sum(r for r,_,_ in moves)==N-k
            for r,g,d in moves:
                assert r>=0
                if not r:continue
                pair=new[g,d]
                pair[0]+=allways*r
                pair[1]+=safe*r
        denom=fact[N]//fact[N-k-1]
        assert sum(p[0] for p in new.values())==denom
        fixed=first=0
        for (f,c),p in new.items():
            H=A-sum(s*n for s,n in zip(sizes,c))
            if 2*H*t.denominator >= t.numerator*(A+H+f):
                fixed+=p[0];first+=p[1];p[1]=0
        crossing+=first*fact[N-k-1]
        assert crossing+sum(p[1] for p in new.values())*fact[N-k-1]==fact[N]
        out.append((Q(fixed,denom),Q(first,denom),Q(crossing,fact[N])))
        states=new
    return out

def brute(N,L,t):
    # Directly label points in separated runs and expand the predicted set.
    runs=[];j=0
    for s in L:
        runs.append(set(range(j,j+s)));j+=s+1
    truth=set.union(*runs)
    counts=[[0,0,0] for _ in range(N)]
    for order in permutations(range(N)):
        seen=set();hit=False
        for k,p in enumerate(order):
            seen.add(p)
            adjusted=seen.copy()
            for r in runs:
                if r & seen:adjusted.update(r)
            ok=Q(2*len(adjusted&truth),len(adjusted)+len(truth))>=t
            counts[k][0]+=ok;counts[k][1]+=ok and not hit
            hit=hit or ok; counts[k][2]+=hit
    return [tuple(Q(x,factorial(N)) for x in row) for row in counts]

def formula(N,L,t):
    # Requires every event to be hit. Inclusion-exclusion over missed events.
    A=sum(L); r=int(2*A*(1-t)/t)+1
    assert Q(2*(A-min(L)),2*A-min(L))<t
    B=N-A
    if r>B:return Q(1)
    return sum(Q((-1)**mask.bit_count()*comb(B,r),comb(B+sum(x for i,x in enumerate(L) if mask>>i&1),r)) for mask in range(1<<len(L)))

def save(name,head,rows):
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rows)

def chart(lines):
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="490" viewBox="0 0 900 490">','<rect width="900" height="490" fill="#fafafa"/>','<g font-family="Arial,sans-serif" fill="#142c3b">','<text x="54" y="40" font-size="22" font-weight="bold">Random rankings reaching PA-F1 ≥ 0.95</text>','<text x="54" y="68" font-size="15">200 points · 40 positives · solid = scan through k · dashed = fixed k</text>']
    for i in range(6):
        y=407-i*60
        svg.append(f'<path d="M78 {y}H841" stroke="#d4dddd"/><text x="31" y="{y+5}">{i*20}%</text>')
    for k in [1,5,10,15,20,25,30]:
        x=78+(k-1)*26
        svg.append(f'<text x="{x}" y="433" text-anchor="middle">{k}</text>')
    for i,(label,arr,color) in enumerate(lines):
        pts=' '.join(f'{78+k*26},{407-300*float(row[2]):.3f}' for k,row in enumerate(arr[:30]))
        svg.append(f'<polyline points="{pts}" stroke="{color}" stroke-width="2.7" fill="none"/>')
        # Explicit dashes for renderers that ignore SVG stroke-dasharray.
        parts=[]
        for k,(a,b) in enumerate(zip(arr[:29],arr[1:30])):
            x=78+26*k; y=407-300*float(a[0]);dy=300*float(a[0]-b[0])
            length=(26**2+dy**2)**0.5
            for d in range(0,int(length),10):
                start=d/length;end=min(1,(d+6)/length)
                parts.append(f'M{x+26*start:.3f} {y+dy*start:.3f} L{x+26*end:.3f} {y+dy*end:.3f}')
        path=' '.join(parts)
        svg.append(f'<path class="fixed" d="{path}" stroke="{color}" stroke-width="2.3" fill="none"/>')
        svg.append(f'<text x="{90+i*185}" y="97" font-weight="bold" fill="{color}">{label}</text>')
    svg+=['<text x="454" y="470" text-anchor="middle">Number of alarms k</text></g></svg>']
    (OUT/'scan.svg').write_text('\n'.join(svg),encoding='utf-8')

if __name__=='__main__':
    for N,L,t in [(8,[2,2],Q(4,5)),(8,[3,1],Q(3,4)),(7,[1,1,1],Q(2,3)),(8,[4],Q(1))]:
        arr=paths(N,L,t)
        assert arr==brute(N,L,t)
        print('PASS all permutations',N,L,t,factorial(N))
    N=200; results=[]; detail=[];lines=[]
    for label,L,color in [('40',[40],'#006655'),('20 + 20',[20,20],'#3058ad'),('36 + 4',[36,4],'#b95214'),('4 x 10',[10]*4,'#803880'),('8 x 5',[5]*8,None),('mixed',[4,6,10,20],None),('raw',[1]*40,None)]:
        for t in [Q(4,5),Q(9,10),Q(19,20),Q(1)]:
            arr=paths(N,L,t)
            if Q(2*(40-min(L)),80-min(L))<t and len(L)<=12:
                assert formula(N,L,t)==arr[-1][2]
            peak=max(range(N),key=lambda k:arr[k][0])
            f,s=arr[4][0],arr[-1][2]
            results.append([label,t,f,arr[4][2],peak+1,arr[peak][0],s,float(f),float(arr[peak][0]),float(s)])
            if t==Q(19,20):
                if color:lines.append((label,arr,color))
                print(label,'fixed5, best fixed k/prob, scan:',float(f),peak+1,float(arr[peak][0]),float(s))
            for k,row in enumerate(arr,1):
                detail.append([label,t,k,*row])
    save('summary.csv',['events','threshold','fixed5','scan5','best_k','best_fixed','scan_all','p5','pbest','pscan'],results)
    save('paths.csv',['events','threshold','k','fixed','first','scan'],detail)
    chart(lines)
    sweep=[]
    for t in [Q(4,5),Q(9,10),Q(19,20),Q(1)]:
        prev=Q(0)
        for j in range(1,21):
            L=[40-j,j]
            arr=paths(N,L,t)
            need=Q(2*(40-j),80-j)<t
            prob=arr[-1][2]
            if need:
                assert prob==formula(N,L,t) and prob>=prev
                prev=prob
            sweep.append([t,j,40-j,need,prob,float(prob)])
    save('split.csv',['threshold','small','large','need_both','scan','probability'],sweep)
    print('PASS 80 two-event splits; monotonicity within all-hit regime')
    print('PASS mass conservation and applicable inclusion-exclusion checks',len(detail),'rows')
