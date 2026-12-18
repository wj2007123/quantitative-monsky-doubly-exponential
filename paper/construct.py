"""Build an example of the v3 proof, then verify it exactly.
Usage: python construct.py 31 [output.json]
Standard library only. The iteration is a heuristic for finding parameters.
Certification is independent of convergence. Cost grows rapidly with N.
"""
import json
import sys
from pathlib import Path
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from check import verify, require, points

def seed(a,b):
    u=1-(2+a+b)/(7*(1+a+b))
    r=u*(1+b)
    intercept=(1+u*a)/(1-r)  # horizontal intercept D in the manuscript
    x=(2+a+b)/(7*intercept)
    G=(1-x)*(1-3*x)*(1-6*x)/((1-2*x)*(1-5*x))-r
    return u,r,intercept,x,G

def layer(n,a,b,c,g):
    H=(1+D(4)/n)*(2+a+b)/(2+c+g)
    w=H-1
    z=w+H*g-a
    B=b*z/((1+a)*(1+b))
    A=(H*g-a*(1+B))/w
    return H,A,b*H*(1+g)/(1+a),-A*A*(1+a)*(1+b)/((2+A)*z)

def search(k,prec):
    a=[D("-0.00161")]+[D(0)]*k
    b=[D(0)]*(k+1)
    tol=D(10)**(-prec+10)
    for _ in range(2*prec):
        c,g=list(a),list(b)
        c[0]-=D("9.4")*seed(a[0],b[0])[-1]
        for j in range(k):
            _,_,c[j+1],g[j]=layer(7+4*j,a[j],b[j],a[j+1],b[j+1])
        if max(abs(x-y) for x,y in zip(c+g,a+b)) < tol:
            return c,g
        a,b=c,g
    raise ArithmeticError("No convergence. No certificate issued.")

def build(N):
    require(N>=11 and N%2==1,"expected odd N >= 11")
    k,extra=divmod(N-11,4)
    d=k+4
    bound=F(21,32000)**(2**k)
    threshold=64*d/bound
    M=1<<((threshold.numerator-1)//threshold.denominator).bit_length()
    with localcontext() as ctx:
        ctx.prec=M.bit_length()*30103//100000+36
        a,b=search(k,ctx.prec)
        nodes=[{"kind":"corner"} for _ in range(4)]
        params=[]
        tri=[]
        def marks(i,j,*ts):
            m=len(ts)
            nums=[((M-m-1)*F(t))//1+idx for idx,t in enumerate(ts,1)]
            require(all(0<t<1 for t in ts) and nums==sorted(set(nums)), "bad order")
            indexes=[]
            for num in nums:
                indexes.append(len(nodes))
                nodes.append(dict(kind="aff",a=i,b=j))
                params.append(str(F(num,M)))
            return indexes
        def mark(i,j,t): return marks(i,j,t)[0]
        P,U,V,S=range(4)
        if extra:
            t=D(N-2)/N
            E,T=mark(P,U,t),mark(S,V,t)
            tri.extend([[E,U,V],[E,V,T]])
            U,V=E,T
        for j in range(k,-1,-1):
            if j==k:
                c=g=D(0)
            else:
                U,S=S,U  # undo the coordinate interchange
                c,g=a[j+1],b[j+1]
            H,A,_,_=layer(7+4*j,a[j],b[j],c,g)
            E=mark(P,U,1/H)
            T=mark(S,V,(1+a[j])/(H*(1+g)))
            L=mark(E,T,(1+A)/(2+A))
            mid=mark(U,V,D("0.5"))
            tri.extend([[E,U,L],[U,mid,L],[mid,V,L],[L,V,T]])
            U,V=E,T
        u,r,h,x,_=seed(a[0],b[0])
        R=mark(U,V,u)
        tri.append([S,R,V])
        ratios=[D(1),D(1)]
        ts=[[],[]]
        path=[1,0,1,0,0,1]
        for i,rail in enumerate(path,1):
            ratios[rail]*=(1-i*x)/(1-(i-1)*x)
            if len(ts[rail])<2:
                ts[rail].append((1-ratios[rail])/(1-r) if rail else (1-ratios[rail])*h)
        targets=[iter(marks(P,U,*ts[0])+[U]),iter(marks(S,R,*ts[1])+[R])]
        ends=[P,S]
        for rail in path:
            z=next(targets[rail])
            tri.append(ends+[z])
            ends[rail]=z
    rec=dict(n=N,nodes=nodes,triangles=tri,u_fraction=params)
    Rval=verify(rec)
    require(0<Rval<bound,"range check")
    require(all(M**d%t.denominator==0 for pt in points(rec) for t in pt),"grid")
    if N==39:
        require(Rval<F("3.329e-411"),"manuscript example")
    return rec,Rval

if __name__=="__main__":
    rec,r=build(int(sys.argv[1]))
    print("PASS: n =",rec["n"],"exact 0 < R < B_k. Approximate R =",format(D(r.numerator)/D(r.denominator),".7e"))
    if len(sys.argv)>2:
        with Path(sys.argv[2]).open("x",encoding="utf8") as f:
            json.dump(rec,f,indent=1)
