#set document(title:"Primorial thresholds in the lonely runner spectrum under one-speed replacements",author:"Haoqin Zhang")
#set page(paper:"a4",margin:(x:27mm,y:26mm),numbering:"1",header:context if counter(page).get().first()>1 {
 set text(size:9pt)
 [Haoqin Zhang #h(1fr) #smallcaps[Primorial thresholds in the lonely runner spectrum]]
 line(length:100%,stroke:0.35pt)
})
#set text(font:("Libertinus Serif","SimSun"),size:11.5pt,lang:"en")
#set par(justify:true,leading:0.73em,spacing:0.91em)
#set heading(numbering:"1.")
#show heading: it=>block(above:1.4em,below:0.85em,text(size:14pt,it))
#set math.equation(numbering:"(1)")
#let tag(t)=strong[#t#h(0.32em)]
#let proof=emph[Proof. #h(0.25em)]
#let end=[#h(1fr)$square$]
#let ml=math.op("ML")
#let P=math.cal("P")
#let E=math.cal("E")
#let tab(cols,..xs)=align(center,table(columns:cols,align:center,stroke:none,inset:(x:8pt,y:5pt),table.hline(stroke:0.75pt),..xs.pos(),table.hline(stroke:0.75pt)))
#let mid=table.hline(stroke:0.35pt)
#let cap(t)=align(center,text(size:10.4pt,t))
#align(center)[
#text(size:19pt,weight:"bold")[Primorial thresholds in the lonely runner spectrum\ under one-speed replacements]

#v(4pt)
#text(size:13pt)[Haoqin Zhang (张皓钦)]

Shanghai Jiao Tong University

#text(size:10pt)[21 December 2026]
]
#block(inset:(x:1.5em,y:3pt))[
#set text(size:10.6pt)
*Abstract.* Replace one speed in $ {1,...,n}$ by an integer larger than $n$. If the maximum loneliness is $s/d<1/n$ in lowest terms, how large can the integer $k=d-n s$ be? We show that for each $k>=2$ the first possible dimension is exactly one plus the product of the primes up to $2k$. In that dimension one fixed deletion realizes all deviations from 1 through $k$ by varying the inserted speed. The proof gives a formula for deletions in the upper half and a list of thirteen exceptions below the cutoff for deletions in the lower half. We also determine the leading asymptotic density of dimensions supporting $k$ and a second term that depends on its parity.
]
#text(size:10pt)[*Keywords.* Lonely runner spectrum, primorial, rational approximation, natural density.\
*2020 Mathematics Subject Classification.* 11J71, 11B05.]
= Introduction
Write $[n]={1,...,n}$ and let $norm(x)$ denote distance to the nearest integer. For $n>=3$, $1<=r<=n$ and an integer $w>n$, set
$ V(n,r,w)=([n] without {r}) union {w}, quad ml(V)=max_(t in RR) min_(v in V) norm(v t). $
We count moving speeds only. Below $1/n$, write $ml=s/d$ in lowest terms and call $k=d-n s$ the *deviation*. Reduction matters: the normalized quantity $1/ml-n$ is $k/s$. Put $P(x)=product_(p<=x) p$, with products indexed by $p$ restricted to primes.

#tag[Theorem 1.] For each integer $k>=2$, the least dimension admitting deviation $k$ among the sets in (1) is $P(2k)+1$. The minimizing pair $(r,w)$ is unique. In fact, if $P(2k) ∣ (n-1)$ and $p$ is the first prime not dividing $n-1$, then
$ ml(V(n,n-1,(p-j)(n-1)))=(p-j)/(n(p-j)+j) quad (1<=j<=k). $

Kravitz \[1\] proposed that only $k=1$ occurs below the cutoff. Fan and Sun \[2\] disproved this and proposed $k<=n/2$ in Conjecture 6.1. Theorem 1 implies this bound for (1), since a prime between $k$ and $2k$, together with 2, gives $P(2k)>2k$ by Bertrand’s postulate. The restriction to (1) is essential: \[2\] already gives deviation 3 with six speeds, whereas here it first occurs at 31.

The proof separates two effects. Two symmetric test times force a large inserted speed when the deleted speed is small; a whole interval of test times forces an incompatible upper bound. For large deletions the problem instead reduces to a gap between integers coprime to the deleted speed. Prime factors forced by this gap give both the sharp threshold and a density estimate.
#pagebreak()
= Deleting a speed above the midpoint
Goddyn and Wong \[3\] classified tight multiples, i.e. replacements $w=q r$ giving $ml=1/(n+1)$. Zhang \[4, Theorem 1.2\] classified all tight one-entry modifications. We use the same geometry of uncovered times, but ask which values fall below $1/n$, including the non-tight ones. Our $n$ is one less than the parameter in \[4\].

#tag[Proposition 2.] Let $2r>n$, put $h=n-r$, and define
$ b=min{j in ZZ:j>h, gcd(j,r)=1}. $
If $r$ does not divide $w$, then $ml=1/r$. Otherwise write $w=q r$. Then
$ ml(V(n,r,q r))=max{1/(n+1),q/(q r+b)}. $

#proof The retained speeds include $[r-1]$. Two of $0,t,...,(r-1)t$ on the circle have circular distance at most $1/r$, giving the upper bound $1/r$. If $r$ does not divide $w$, equality holds at $t=1/r$.

Now let $w=q r$. Suppose the minimum distance at time $t$ is $D>1/(n+1)$. Applying the same argument to $0,t,...,n t$, the only possible short difference is $r$. After reflection and translation by an integer, write
$ t=a/r+delta, quad 0<=delta<=1/(r(n+1)), quad 0<=a<r, quad a in ZZ. $
If $g=gcd(a,r)>1$, the retained speed $r/g$ gives distance at most $1/(g(n+1))$, a contradiction. Choose the unique $v in (h,n]$ with $a v equiv -1 (mod r)$. It is coprime to $r$, hence retained, and $v>=b$. Since $v delta<1/r$,
$ D<=min{q r delta,1/r-b delta}<=q/(q r+b). $

For attainment, first suppose $b>=q(h+1)$. At $t=1/(n+1)$ the new speed has residue $-q(h+1)$ modulo $n+1$. This is nonzero because $q(h+1)<=b<=n$, and all retained speeds also have nonzero residue.

Otherwise set $D=q/(q r+b)$, take $a b equiv -1 (mod r)$ and use $delta=D/(q r)$. The new speed has distance $D$. A retained speed starts at phase $j/r$ at time $a/r$, with $1<=j<=r-1$, since $2r>n$. Its displacement is at most $n delta<1/r$, as $q>=2$. If $j<=r-2$, the new phase lies between $1/r$ and $1-1/r$. If $j=r-1$, then $v equiv b (mod r)$ and $v<=b$ because $b+r>n$. Its new distance is at least $1/r-b delta=D$. This includes the boundary $h=r-1$, where $b=r+1$. #end

#tag[Consequence.] The baseline has deviation 1, as does the case $h=0$ when $w=q r$. For $h>=1$ the strict band $1/(n+1)<ml<1/n$ is equivalent, for multiples, to
$ q h<b<q(h+1), quad "and then" quad k=(b-q h)/gcd(b,q). $
Thus $q>=k+1$ and $b>=(k+1)h+k$. These inequalities force the prime divisibility used in Section 4.
#pagebreak()
= Deleting a speed at or below the midpoint
#tag[Proposition 3.] For $2r<=n$, precisely the thirteen triples in Table 1 have $ml<1/n$. All have deviation 1.

#proof Use $h,b$ as in (3). We have $b<=n$ and $b<2h$: if $n=2r$, then $r>=2$ and $b=r+1$. Choose $a b equiv -1 (mod r)$, taking $a=0$ for $r=1$. Consider
$ t=(a+x)/r, quad 1/(2n)<=x<=h/(n b). $
Every retained speed has distance at least $1/n$ throughout this interval. Indeed, for $v=m r$ we have $2<=m<=n/r$ and $1/n<=m x<=h/(r b)<=1-1/n$; the last inequality follows from $b>=h+1$ and $n=r+h$. Other speeds begin at a nonzero residue $j/r$ and move by less than $1/r$. Only $j=r-1$ can cause trouble, but then $v<=b$ since $b+r>n$, and $(1-v x)/r>=1/n$.

The reflected endpoint $(a-1/(2n))/r$ also works for the retained speeds: nonzero residues move by at most $1/(2r)$, and multiples have the same distances as at the positive endpoint. If $ml<1/n$, both endpoint phases for $w$ lie within $1/n$ of integers. Their difference $w/(n r)$ is within $2/n$ of an integer, necessarily positive since $w>n>=2r$. Furthermore, the entire image of (8) under multiplication by $w$ lies in one open interval of length $2/n$ about an integer. Thus
$ (n-2)r<w<(4r b)/(2h-b). $

For $n>=37$ we claim $2h-b>=5$. This is immediate if $n-2r>=5$. Otherwise $r>=17$ and $h<=r+4$. There is a unit $u$ modulo $r$ with $4<u<=r/2+2$: take $(r-1)/2$ for odd $r$, and $r/2+1$ or $r/2+2$ for $r$ divisible by 4 or congruent to 2 modulo 4, respectively. Then $b<=r+u$ and $2h-b>=r-u>=5$. Now $5(n-2)>=4n>=4b$, contradicting (9).

For $3<=n<=36$, (9) leaves 133 triples. Section 6 gives the finite verification. #end
#cap[Table 1. All lower-half exceptions. Each entry is $w:ml$, grouped by $(n,r)$.]
#tab(2,[$(n,r)$],[Inserted speed and maximum loneliness],mid,
[$(3,1)$],[$5:2/7$],
[$(4,2)$],[$5:2/9 quad 7:1/5 quad 14:4/17$],
[$(5,2)$],[$7:2/11 quad 9:1/6 quad 11:3/16 quad 18:2/11 quad 27:6/31$],
[$(6,2)$],[$9:2/13$],[$(7,2)$],[$11:2/15$],
[$(9,4)$],[$30:4/37$],[$(13,6)$],[$69:3/40$])

The two entries with $ml=1/(n+1)$ are the sporadic tight examples in \[4\]. For example, the entry at $(n,r)=(4,2)$ with $w=14$ has a peak at $t=7/17$: the speeds $3$ and $14$ have complementary phases $4/17$ and $13/17$.
#pagebreak()
= The first dimension and the extremal construction
#tag[Proof of Theorem 1.] Let $k>=2$. Propositions 2 and 3 reduce the problem to (7) with $1<=h<r$. By definition of $b$, every prime in $(h,b)$ divides $r$. Moreover,
$ P(k+1) ∣ r. $
Indeed, if a prime $p<=k+1$ did not divide $r$, the first power of $p$ exceeding $h$ would be coprime to $r$ and at most $p h<=q h<b$, which contradicts (3).

If $h<=k+1$, (10) and $b>=2k+1$ give $P(2k) ∣ r$. In particular $n=r+h>=P(2k)+1$, with equality possible only at $h=1$.

Suppose now that $h>=k+2$. We show that $r>P(2k)$ even if some primes below $h$ are missing. Besides (10), we have the disjoint prime factors
$ M=product_(h<p<=(k+1)h) p quad "with" quad M ∣ r. $
For $k=2$ already $P(k+1)=P(2k)$ and $M>1$ by Bertrand's postulate. For $k=3,4$ the only extra prime required is 5 or 7 respectively. If it exceeds $h$ it already divides $M$; otherwise Bertrand's postulate gives a larger prime in $(h,2h)$.

For $k>=5$ use the bounds $pi(x)>x/log x$ for $x>=17$ and $pi(x)<1.256 x/log x$ for $x>1$ from Rosser and Schoenfeld \[5, Corollary 1\], with natural logarithms. Since $k+1<h$,
$ log M &>= (pi((k+1)h)-pi(h)) log h \
 &> ((k+1)/2-1.256)h > k log 4. $
The product of the primes in $(k+1,2k]$ divides $binom(2k,k)<4^k$. Thus (10) and (11) give the desired strict inequality.

Conversely, suppose $P(2k) ∣ (n-1)$. Set $r=n-1$, so $h=1$. The first integer above 1 coprime to $r$ is the first prime $p$ not dividing $r$, and $p>2k$. For $1<=j<=k$, taking $q=p-j$ gives $q<p<2q$ and $gcd(p,q)=1$. Equation (7) gives (2). At the first dimension we have forced $h=1$, and (7) then forces $q=p-k$, proving uniqueness. #end

#cap[Table 2. First occurrences in the one-speed replacement family.]
#tab(6,[$k$],[$n$],[$r$],[$p$],[$w$],[$ml$],mid,
[2],[7],[6],[5],[18],[3/23],
[3],[31],[30],[7],[120],[4/127],
[4],[211],[210],[11],[1 470],[7/1481],
[5],[211],[210],[11],[1 260],[6/1271],
[6],[2 311],[2 310],[13],[16 170],[7/16183])

For example, 8 and 10 have the same primorial, 210. Deleting 210 in dimension 211 leaves a single choice of deleted speed at the threshold for both deviations 4 and 5. The two inserted speeds differ by exactly 210.
#pagebreak()
= How often does a deviation occur?
Let $E_k$ be the set of dimensions $n>=3$ admitting deviation $k$ in (1). A dimension counts once, regardless of how many replacements realize it. Write $theta(x)=log P(x)$.

#tag[Theorem 4.] For $k>=2$ the set $E_k$ has a natural density $delta_k$. As $k->infinity$,
$ delta_k = 1/P(2k) + bold(1)_(k " odd")/P(3k) + O(exp((-4+o(1)) k)). $
In particular $delta_k tilde.op 1/P(2k)$. The second term comes from deleting $n-2$.

#proof First consider $h=1$. Section 4 proves that the supporting dimensions are exactly $n equiv 1 (mod P(2k))$. For $h=2$, (10) makes $r$ even, so $b$ is the first prime not dividing $r$. Since $b>2q$, (7) becomes $b=2q+k$. Thus $k$ is odd and $b>3k$. Conversely, if $k$ is odd and $P(3k) ∣ (n-2)$, take $r=n-2$ and $q=(b-k)/2$. This integer exceeds $k$ and satisfies (7). The two progressions are disjoint by parity.

For fixed $h>=1$ let $A_h$ denote the supporting dimensions with this deletion offset, keeping $k$ fixed. For a fixed value of $b$, (3) consists of finitely many divisibility tests on $n-h$, hence defines a periodic set up to finitely many initial terms. The existence of an integer $q$ satisfying (7) is then independent of $n$ once $r>h$. For $b>Y>h$, all primes in $(h,Y]$ divide $r$, so the upper density of the discarded dimensions is at most $P(h)/P(Y)$. It follows by periodic approximation that each finite union of the $A_h$ has natural density.

To pass to all offsets, note that $b>=(k+1)h+k$. Put $M_h=P((k+1)h+k-1)/P(h)$. Each dimension in $A_h$ has $n-h$ a positive multiple of $M_h$. Consequently, for every $X$,
$ 1/X abs([1,X] inter union_(h>=H) A_h) <= sum_(h>=H) 1/M_h. $
For fixed $k$, the prime number theorem $theta(y)=y+o(y)$ gives $log M_h tilde.op k h$ as $h->infinity$. Thus the tail tends to zero, proving existence of $delta_k$.

Finally, as $k->infinity$, uniformly in $h>=3$, we have
$ log M_h >= (1-o(1)) k(h+1). $
Indeed, the argument $(k+1)h+k-1$ is at least $4k$, so the relative error in the prime number theorem tends uniformly to zero, while $theta(h)=O(h)$. Summing the resulting geometric bound in (14) from $H=3$ proves (13). #end

#tag[Corollary 5.] The largest deviation realized in some dimension $n<=X$ is asymptotic to $(log X)/2$. This follows by inverting $log P(2k) tilde.op 2k$ in Theorem 1.

#tag[Normalized values.] Every reduced fraction $j/q in (0,1)$ occurs as $1/ml-n$ in infinitely many dimensions. By Dirichlet's theorem take a prime $p>q+j$ congruent to $j$ modulo $q$. Put $h=(p-j)/q$. Take $r>h$ divisible by all primes below $p$ but not by $p$. Then $b=p$ in (3), so (4) at $n=r+h$ gives $ml=q/(n q+j)$. This statement varies the dimension; it does not assert density at any fixed $n$.
#pagebreak()
= Finite certificate and reproducibility
For Proposition 3, loop over $3<=n<=36$ and $1<=r<=floor(n/2)$. Starting at $h+1$, increment until the first integer coprime to $r$ to obtain $b$. The inclusive bounds on $w$ are
$ max(n,(n-2)r)+1 <= w <= floor((4r b-1)/(2h-b)). $
Only 13 pairs $(n,r)$ give a nonempty range. Two exact tests on the resulting 133 triples yield the same 13 exceptions and 120 exclusions.

#tag[Peak enumeration.] The lower envelope of the functions $norm(v t)$ is piecewise linear. At a positive maximum below $1/2$, active lines of opposite slopes meet, so $(u+v)t$ is integral for distinct speeds $u,v$. At $1/2$ all phases are half-integral and the same conclusion holds. Thus for every distinct pair it suffices to try $t=a/(u+v)$ with $1<=a<=(u+v)/2$, by reflection. For $d=u+v$ one compares the least residue distance over all speeds, divided by $d$, using the smaller of $a v$ and $-a v$ reduced modulo $d$ for each speed $v$. The script #raw("finite.py") compares fractions by cross multiplication.

#tag[Interval certificate.] To certify a claimed value $D$, intersect over the speeds $v$ the sets
$ union_(j=0)^(v-1) [(j+D)/v,(j+1-D)/v]. $
The closed intersection must be nonempty and the corresponding open intersection empty. For an exclusion only the closed test at $D=1/n$ is needed. The script #raw("intervals.py") uses exact rational endpoints. Both tests can be reproduced with standard Python 3, with assertions enabled.

#tag[Data and methods.] The #link("https://github.com/catavecljr/research-draw-round-1/tree/main/runner/preprint")[source, scripts and transcripts] are in the #raw("runner/preprint") directory of the GitHub repository #raw("catavecljr/research-draw-round-1"). Among dimensions through 10,000, (7) gives 1,710 supporting deviation 2, of which 1,666 arise from $h=1$. For deviation 3 these counts are 380 and 333. This scan is illustrative only. OpenAI Codex assisted with mathematical development, writing and verification. DeepSeek assisted with batch verification code. This preprint has not been peer reviewed.
#heading(numbering:none)[References]
#set text(size:10.3pt)
#set par(hanging-indent:1.65em,leading:0.43em,spacing:0.53em)
\[1\] N. Kravitz. Barely lonely runners and very lonely runners: a refined approach to the Lonely Runner Problem. _Combinatorial Theory_ *1* (2021), no. 17. #link("https://arxiv.org/abs/1912.06034")[arXiv:1912.06034].

\[2\] H. T. Fan and A. Sun. Amending the Lonely Runner Spectrum Conjecture. _Electronic Journal of Combinatorics_ *33* (2026), no. 1, P1.38. #link("https://arxiv.org/abs/2306.10417v2")[arXiv:2306.10417v2].

\[3\] L. Goddyn and E. B. Wong. Tight instances of the lonely runner. _Integers_ *6* (2006), A38.

\[4\] Y. Zhang. Tight instances of the Lonely Runner Conjecture: one-entry modifications and the growth of speeds. Preprint, 2026. #link("https://arxiv.org/abs/2608.13599v3")[arXiv:2608.13599v3].

\[5\] J. B. Rosser and L. Schoenfeld. Approximate formulas for some functions of prime numbers. _Illinois Journal of Mathematics_ *6* (1962), 64–94.

