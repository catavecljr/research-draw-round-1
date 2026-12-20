"""Generate a vector plot using only the standard library."""
from pathlib import Path
from math import pi,sin,cos,log2
import json,csv
out=Path(__file__).resolve().parents[1]/'results'
E=json.loads((out/'summary.json').read_text())['edges']
data=list(csv.DictReader((out/'thresholds.csv').read_text().splitlines()))
s=['<svg xmlns="http://www.w3.org/2000/svg" width="980" height="680" viewBox="0 0 980 680"><rect width="100%" height="100%" fill="#fafafa"/>']
def txt(x,y,t,size=15,col='#142f44',anchor='start'):
    s.append(f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" text-anchor="{anchor}" fill="{col}">{t}</text>')
def line(x,y,u,v,c,w):
    s.append(f'<path d="M{x:.3f} {y:.3f} L{u:.3f} {v:.3f}" stroke="{c}" stroke-width="{w}"/>')
def dot(x,y,r,c):
    s.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{c}"/>')
txt(36,43,'Heawood subdivisions   /   Optimal markings and switching probabilities',24)
txt(36,72,'Colored edges have length q + 1.   A wins below the crossing, B above it.',16)
cols=['#007873','#bd4829']
for k,(r,label,mask) in enumerate([(9,'A',301283),(9,'B',317642),(12,'A',354139),(12,'B',318299)]):
    c=cols[k//2];cx=132+k*238
    def xy(i):
        t=pi*(2*i if i<7 else 2*(i-7)-1)/7
        return cx+90*sin(t),187-90*cos(t)
    for val in (0,1):
        for i,(a,b) in enumerate(E):
            if (mask>>i)&1==val:line(*xy(a),*xy(b),c if val else '#c2cbd1',4 if val else 1.5)
    for i in range(14):dot(*xy(i),4,'#18384b')
    txt(cx,307,f'r = {r}    {label}  /  {mask}',16,c,'middle')
txt(36,358,'Scaled switching probability  q p*',20)
X=lambda q:90+82*log2(q)
Y=lambda z:606-690*(z-.1)
for t in (.1,.2,.3,.4):
    line(90,Y(t),910,Y(t),'#d8dfe3',1);txt(77,Y(t)+5,str(t),14,anchor='end')
for i in range(11):txt(X(2**i),637,str(2**i),14,anchor='middle')
line(90,Y(.322313640987458),910,Y(.322313640987458),'#748591',1.5)
txt(910,433,'limit 0.322314',14,anchor='end')
for i,r in enumerate((9,12)):
    pts=[(X(int(z['q'])),Y(float(z['q_times_p']))) for z in data if int(z['r'])==r]
    for a,b in zip(pts,pts[1:]):line(*a,*b,cols[i],2.5)
    for p in pts:dot(*p,3.7,cols[i])
    txt(630+120*i,358,f'r = {r}',17,cols[i])
txt(500,663,'short length q  (log scale)',15,anchor='middle')
(out/'switch.svg').write_text('\n'.join(s+['</svg>']),encoding='utf-8')
print('switch.svg: 4 templates,',len(data),'crossing intervals')
