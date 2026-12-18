"""Independent rational checks for Paper A, v3. Run with Python 3.10+.
No reliance on the search process, previous verifier or reported decimal ranges.
The analytic existence argument itself is in the manuscript.
"""
from fractions import Fraction as F
from pathlib import Path
import json
import hashlib
from collections import Counter

def require(condition, why):
    if not condition:
        raise ValueError(why)

def constants():
    d = F(1,100000)
    def p(x):
        return (1-x)*(1-3*x)*(1-6*x)/((1-2*x)*(1-5*x))
    for a in (-F(1,560),F(0)):
        def u(b): return 1-(2+a+b)/(7*(1+a+b))
        l,h = u(-d),u(0)
        L,H = l*(1-d),h
        low = (2+a-d)*(1-H)/(7*(1+a*l))
        high = (2+a)*(1-L)/(7*(1+a*h))
        require(0 < low <= high < F(1,6), "seed domain")
        if a:
            require(p(low) < F(".714014") < F(".714021") < L, "left face")
        else:
            require(p(high) > F(".714446") > F(".714286") > H, "right face")
    e,eta = F(1,560),F(5,8)
    require(7**3*e < eta and eta**2*F(11,7)**3/75 < eta, "radii")
    require(eta/120 == F(1,192) and e/192 < d and eta/75 == F(1,120),"scales")
    lo,hi = F("3.95"),F("4.05")
    ne = eta/49
    require(ne < F(".013") and e < F(".002"), "smallness")
    ratio = F(11,7)*(1+F(1,192)+F(2,120))/(2-2*e/120)
    require(ratio < F(".82") and ne*ratio < F(".05"),"width")
    require((1+hi/7)/(1-e) < F("1.60"),"next tilt")
    require(F("1.60")*ne/120 < lo/1000, "gamma")
    require((e/192)*(hi/7+e)/(1-e)**2 < F(".001"), "B")
    require(ne/lo < F(".004"),"A")
    require(F("1.99")*F(".999")*lo**3 > 120,"feedback")
    require(F(11,14)*ne < F(".05") and 8*(2-e)**2 > 30, "closing")
    require(7**2 * 15**3 * 30 > 2 * 75**2, "range vs half radius")
    q1 = F(105**3,42000**2)
    require(q1 == F(21,32000) and q1**2*2**21 < 1, "decay")
    require(F(21,4)**4 > F("1.10")**4*2**9, "uniform constant")
    print("PASS: rational endpoints, box bounds, closure and decay constants")

def points(rec):
    """Solve the full affine system for both coordinates by rational elimination."""
    nodes = rec['nodes']
    m = len(nodes)
    rows = [[F(i==j) for j in range(m)]+[F(0),F(0)] for i in range(m)]
    square = [(0,0),(1,0),(1,1),(0,1)]
    data = iter(map(F,rec['u_fraction']))
    for i,v in enumerate(nodes):
        if i<4:
            require(v["kind"]=="corner","corner")
            rows[i][-2:]=list(map(F,square[i]))
        elif v['kind']=='free':
            rows[i][-2:]=[next(data),next(data)]
        else:
            require(v['kind']=='aff' and 0<=v['a']<m and 0<=v['b']<m,"node type")
            t=next(data)
            require(0<t<1,"interpolation")
            rows[i][v['a']]-=1-t
            rows[i][v['b']]-=t
    require(next(data,None) is None,"extra parameters")
    for i in range(m):
        j=next(j for j in range(i,m) if rows[j][i])
        rows[i],rows[j]=rows[j],rows[i]
        row=rows[i]=[v/rows[i][i] for v in rows[i]]
        for j in range(m):
            if i!=j and rows[j][i]:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],row)]
    return [tuple(row[-2:]) for row in rows]

def det(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def verify(rec):
    xy=points(rec)
    require(all(0<=v<=1 for p in xy for v in p), "outside")
    tri=rec['triangles']
    require(len(tri)==rec['n'] and all(0<=v<len(xy) for t in tri for v in t), "indices")
    weights=Counter()
    def boundary(poly,coef):
        for p,q in zip(poly,poly[1:]+poly[:1]):
            lo,hi=sorted((p,q))
            chain=sorted({r for r in xy if lo<=r<=hi and not det(lo,hi,r)})
            for edge in zip(chain,chain[1:]):
                weights[edge]+=coef if p<q else -coef
    boundary(xy[:4],-1)
    areas=[]
    for t in tri:
        a,b,c=(xy[v] for v in t)
        s=det(a,b,c)
        require(s!=0,"degenerate")
        areas.append(abs(s)/2)
        boundary([a,b,c] if s>0 else [a,c,b],1)
    require(sum(areas)==1,"area sum")
    # Oriented boundary cancellation gives winding number one off the edges.
    require(not any(weights.values()),"boundary mismatch")
    return max(areas)-min(areas)

bounds = ["5.682253e-8","3.595181e-9","7.939527e-12","7.186797e-15",
          "7.383126e-20","1.159524e-25","2.177732e-35","9.008758e-47",
          "5.078576e-66","1.334449e-88","6.295567e-127"]

if __name__=="__main__":
    constants()
    content=Path(__file__).with_name("dissections.json").read_bytes()
    print("dissections.json SHA256",hashlib.sha256(content).hexdigest())
    records=json.loads(content)
    require([r["n"] for r in records]==[11,13,15]+list(range(11,32,2)), "counts")
    distinct=set()
    geometries=set()
    for i,rec in enumerate(records):
        r=verify(rec)
        n=rec["n"]
        s=bounds[(n-11)//2]
        require(0<r<F(s), "upper bound")
        xy=points(rec)
        geometries.add(tuple(sorted(tuple(sorted(xy[j] for j in t)) for t in rec["triangles"])))
        distinct.add(json.dumps([rec[k] for k in ("nodes","u_fraction","triangles")],sort_keys=True))
        print("PASS",i+1,"n =",n," 0 < R <",s)
    print("Checked",len(records),"entries,",len(distinct),"distinct input triples,",len(geometries),"distinct geometric dissections.")
    require(len(geometries)==11,"geometry count")
