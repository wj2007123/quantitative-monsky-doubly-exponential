"""Optional algebra cross-check, tested with SymPy 1.13.1."""
import sympy as s
a,b,n,A,B,w,g=s.symbols("a b n A B w g")
def eq(x,y):
    if s.cancel(x-y)!=0:
        raise ValueError((x,y))
def area(p,q,r):
    return ((q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]))/s.Integer(2)
P,E,S=(0,0),(1,0),(0,1)
F=(1+A,1+B)
L=(0,(1+A)/(2+A))
M=(1+A/2,(1+B)/2)
U=area(P,E,L)
V=area(E,M,L)
eq(U,area(L,F,S))
eq(V,area(M,F,L))
eq(V-U,(A**2+B*(2+A))/(4*(2+A)))
eq((V-U).subs(B,-A*A/(2+A)),0)
eq(((V-U)/(2*(U+V))).subs(B,0),A*A/(2*(2+A)**2))
print("PASS: four signed areas and closing-layer range")
F=(1+a,1+b)
u=1-(2+a+b)/(7*(1+a+b))
R=(1+a*u,u*(1+b))
D=R[0]/(1-R[1])
t=(2+a+b)/14
eq(area(S,R,F),t)
eq(area(E,(D,0),R),D/2-6*t)
print("PASS: seed cap and remaining triangle")
H=1+w
gamma=H*g
Dstar=w+gamma-a
bb=b*Dstar/((1+a)*(1+b))
aa=(gamma-a*(1+bb))/w
V0=(H+gamma,1+b*(H+gamma)/(1+a))
eq(area(S,F,V0),0)
eq(1+w*(1+aa)+a*(1+bb),V0[0])
eq((1+b)*(1+bb),V0[1])
ap=b*H*(1+g)/(1+a)
outer=area(P,(H,0),V0)+area(P,V0,S)
eq(outer,H*(2+ap+g)/2)
eq((outer-(2+a+b)/2), w*(1+b)*(2+aa+bb)/2)
print("PASS: collinearity, local frame, inner and outer areas")
wc=4/n+(n+4)*a/(2*n)
Ac=-a/wc
eq(2*Ac**2/((n+4)*(2+Ac)**2),n**2*a**2/(8*(n+4)*(2+a)**2))
eq((n+8)**3/75*n**3/75,(n*(n+8)/(n+4)**2)**3*((n+4)**3/75)**2)
print("PASS: closing identity and transformed recurrence")
