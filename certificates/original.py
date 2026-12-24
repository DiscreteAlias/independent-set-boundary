"""Cross-check the four coefficients using the original activity z.

Let u=z(1+u)^(1-d), y=u/(1+u), theta=log(tau(y)). Set
A_j=[z^j] exp(N theta). The reference numerator is
[z^k] exp(N theta) (1+J-exp(NH)), with J=y^2 and H the log of the
complete block per vertex minus theta. Normalize by A_(k-2).
Formal differentiation gives z theta'=u/(1+2u). Lagrange inversion
gives the two series below. The vanishing condition is independent of
the choice of positive normalizing denominator.
"""
from sympy import symbols, QQ, Rational, binomial, expand, factor, Poly
from math import factorial
from functools import lru_cache
import sys
if not __debug__:sys.exit('This test uses assertions.')

d=symbols('d')
K=QQ.frac_field(d)
one=K.one
zero=K.zero
D=K.from_sympy(d)
def show(f):
    return factor(K.to_sympy(f))
def choose(a,j):
    z=one
    for i in range(j): z*=a-i
    return z/factorial(j)

# log of I(Kdd) per vertex by logarithmic differentiation.
p=[one]+[2*choose(D,j) for j in range(1,8)]
l=[zero]
for j in range(1,8):
    l.append((j*p[j]/(2*D)-sum(i*l[i]*p[j-i] for i in range(1,j)))/j)
# Rooted tree occupancy u/(1+2u), u=z(1+u)^(1-d).
theta=[zero]
for j in range(1,8):
    theta.append(sum((i+1)*(-2)**i*choose(j*(1-D),j-i-1) for i in range(j))/(j*j))
H=[x-y for x,y in zip(l,theta)]
assert H[1:4]==[zero]*3
# The ideal defect excess is (u/(1+u))^2. Apply Lagrange in u.
J=[zero,zero]+[2*choose((1-D)*j-3,j-2)/j for j in range(2,6)]
print('ideal J[2..5]',list(map(show,J[2:])))
print('regular H[4..7]',list(map(show,H[4:])))

# Polynomials in t=1/k modulo t^4 over Q(d). n=N t^2.
unit=(one,zero,zero,zero)
def times(*polys):
    out=unit
    for a in polys:
        out=tuple(sum(out[j]*a[i-j] for j in range(i+1)) for i in range(4))
    return out
def plus(*args):
    return tuple(sum(a[i] for a in args) for i in range(4))
def shift(a,mul,deg):
    return (zero,)*deg+tuple(mul*x for x in a[:4-deg])
def inv(a):
    out=[one/a[0]]
    for j in range(1,4):
        out.append(-sum(a[i]*out[j-i] for i in range(1,j+1))/a[0])
    return tuple(out)

def gap(n):
    @lru_cache(None)
    def r(h,precision):
        # R_h = [z^{k-h-1}]exp(N theta) / (t [z^{k-h}]exp(N theta)).
        # Further recursions cost one t each.
        terms=[unit]
        for m in range(1,precision+1):
            prod=times(*(r(h+i,precision-m) for i in range(1,m+1)))
            terms.append(shift(prod,(m+1)*theta[m+1],m))
        return times((one,-h*one,zero,zero),inv(n),inv(plus(*terms)))
    ratio={2:unit}
    for j in range(3,10):
        ratio[j]=times(ratio[j-1],r(j-1,3))
    terms=[shift(ratio[j],J[j],j-2) for j in range(2,6)]
    for j in range(4,8):
        terms.append(shift(times(n,ratio[j]),-H[j],j-4))
    for j in (8,9):
        h2=sum(H[m]*H[j-m] for m in range(4,j-3))
        terms.append(shift(times(n,n,ratio[j]),-h2/2,j-6))
    return plus(*terms)

# Solve one coefficient at a time without inserting the previous answer.
# The leading gap is 1-H4/n0. Its slope at n0=H4 is 1/H4.
n=[H[4],zero,zero,zero]
for j in (1,2,3):
    f=gap(tuple(n))
    assert all(x==zero for x in f[:j])
    n[j]=-n[0]*f[j]
assert gap(tuple(n))==(zero,)*4
a,b,c,e=n
assert gap((a,b,c,e+1))==(zero,zero,zero,one/a)
print('derived coefficients a,b,c,e',list(map(show,n)))
P=27*D**6-108*D**5+246*D**4-336*D**3+23*D**2+148*D+272
assert a==D*(D-1)**2/8 and b==-5*a+2*(D+1)/3
assert c==P/(36*D*(D-1)**2)
assert c==6*a+(7*D-5)/3+(68-52*D*(D-1))/(9*D*(D-1)**2)
E=-e*135*D**2*(D-1)**4/8
assert E==435*D**5-1575*D**4+1529*D**3-201*D**2+1044*D-616
u=symbols('u')
coeffs=Poly(show(E).subs(d,u+2),u).all_coeffs()
assert all(v>0 for v in coeffs)
print('numerator in d-2, descending',coeffs)
for i in range(2,9):
    print('degree',i,'gives',*[show(v).subs(d,i) for v in n])
assert show(-e/a).subs(d,2)==96
print('coefficient cancellation and strict sign passed')
