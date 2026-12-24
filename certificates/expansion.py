"""Symbolic identities in the fixed-degree proof. SymPy, with d indeterminate."""
import sys
from math import factorial
from sympy import symbols, expand, factor, prod, diff, Poly, Integer, cancel

if not __debug__:
    sys.exit("Run with assertions enabled.")
d,x,u=symbols('d x u')
one=Integer(1)
def choose(v,n):
    return prod(v-i for i in range(n))*one/factorial(n)

# Log of 2(1+y/(1-y)^d)^d - 1, divided by 2d, less log of the tree factor.
P=[one]
logP=[0]
H=[0]
for j in range(1,8):
    p=2*sum(choose(d,i)*choose(d*i+j-i-1,j-i) for i in range(1,j+1))
    P.append(expand(p))
    logP.append(expand(P[j]-sum(i*logP[i]*P[j-i] for i in range(1,j))/j))
    H.append(factor(logP[j]/(2*d)-(d-1 if j%2==0 else one)/j))
a=d*(d-1)**2/8
assert H[1:4]==[0,0,0]
assert H[4:]==list(map(factor,[a,2*a*(d-2)/3,-a*(d-2)*(5*d+17)/18,
                               4*a*(d-2)*(d*d-2*d+12)/45]))
print("H[4:8]",H[4:])

# Truncated polynomials in t through degree 3.
def mul(p,q):
    return [expand(sum(p[i]*q[j-i] for i in range(j+1))) for j in range(4)]
def inverse(q):
    assert q[0]==1
    r=[one]
    for j in range(1,4):
        r.append(expand(-sum(r[i]*q[j-i] for i in range(j))))
    return r

U={2:[one,0,0,0]}
for h in range(2,9):
    den=[one,-x,(1-(d-1)*h)*x,d*((d-2)*h-1)*x*x]
    U[h+1]=mul(mul(U[h],[one,-h,0,0]),inverse(den))
F=[]
for m in range(4):
    term=sum(H[j]*x**(j-4)*U[j][m-j+4] for j in range(4,5+m))
    for j in range(8,7+m):
        h2=sum(H[i]*H[j-i] for i in range(4,j-3))
        term+=h2*x**(j-5)*U[j][m-j+6]/2
    F.append(factor(term))
    print("F",m,"divided by a =",factor(term/a))
assert factor(F[0]-a)==0
assert factor(F[1]-a*(-5+2*(d+1)*x/3))==0
assert factor(F[2]-a*(6-(d+5)*x+(-5*d*d+29*d+16)*x**2/18+a*x**3/2))==0

def eval_at(i,j=0):
    return factor(diff(F[i],x,j).subs(x,1/a))
b=eval_at(1)
c=factor(eval_at(2)-b*eval_at(1,1)/a**2)
e=factor(eval_at(3)-b*eval_at(2,1)/a**2+(b*b-a*c)*eval_at(1,1)/a**3
         +b*b*eval_at(1,2)/(2*a**4))
assert cancel(b+5*a-2*(d+1)/3)==0
assert cancel(c-6*a-(7*d-5)/3-(68-52*d*(d-1))/(9*d*(d-1)**2))==0
P=expand(cancel(36*d*(d-1)**2*c))
assert P==27*d**6-108*d**5+246*d**4-336*d**3+23*d**2+148*d+272
assert c.subs(d,17)==one*211305/64
Q=expand(cancel(-135*d**2*(d-1)**4*e/8))
assert Q==435*d**5-1575*d**4+1529*d**3-201*d**2+1044*d-616
assert Poly(Q.subs(d,u+2),u).all_coeffs()==[435,2775,6329,5973,2988,1620]
assert (-e/a).subs(d,2)==96
print("a,b,c,e",a,b,c,e)
for deg in range(2,6):
    print(deg,*[f.subs(d,deg) for f in (a,b,c,e)])
print("Fixed-degree identities passed.")
