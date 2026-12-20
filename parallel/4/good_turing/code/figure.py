"""Absolute residuals per rare atom, logarithmic axes."""
from pathlib import Path
import csv,math
out=Path(__file__).resolve().parents[1]/'results'
d=list(csv.DictReader((out/'expansion.csv').read_text().splitlines()))
s=['<svg xmlns="http://www.w3.org/2000/svg" width="920" height="520" viewBox="0 0 920 520"><rect width="100%" height="100%" fill="#fafafa"/>']
def text(x,y,z,size=15,c='#153249',anc='start'):
    s.append(f'<text x="{x}" y="{y}" text-anchor="{anc}" font-family="Arial,sans-serif" font-size="{size}" fill="{c}">{z}</text>')
def line(a,b,c,w):
    s.append(f'<path d="M{a[0]} {a[1]} L{b[0]} {b[1]}" stroke="{c}" stroke-width="{w}"/>')
text(36,42,'Good–Turing   /   Absolute error in scaled risk per rare symbol',23)
text(36,74,'m = 10     •     Numerical stationary point vs. asymptotic expansions',16)
X=lambda x:112+179*(math.log10(x)-2)
Y=lambda y:105+23*(-math.log10(y)-2)
for i in range(2,17,2):
    y=Y(10**(-i));line((112,y),(828,y),'#d6dfe3',1);text(98,y+5,'1e-'+str(i),14,anc='end')
for i in range(2,7):text(X(10**i),466,'10^'+str(i),15,anc='middle')
for key,c,lab in [('first','#bd4829','Leading term'),('second','#007873','Two terms')]:
    pts=[]
    for row in d:
        if row['m']!='10':continue
        err=abs(float(row['second_resid_per_symbol'])) if key=='second' else abs(float(row['n2_risk'])-float(row['first']))/9
        pts.append((X(int(row['n'])/10),Y(err)))
    for a,b in zip(pts,pts[1:]):line(a,b,c,2.7)
    for x,y in pts:s.append(f'<circle cx="{x}" cy="{y}" r="4.5" fill="{c}"/>')
    text(pts[2][0]+15,pts[2][1]-10,lab,16,c)
text(470,499,'Sample size / alphabet size',16,anc='middle')
(out/'residuals.svg').write_text('\n'.join(s+['</svg>']),encoding='utf-8')
print('residuals.svg: 2 series of',len(pts),'points')
