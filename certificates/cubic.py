"""Exact arithmetic for the cubic boundary. Python standard library only.

Run directly or via replay.py. No input files. Polynomial coefficients use
integers after clearing a common factor 6 at each elimination step.
"""
from csv import writer
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path
import sys

if not __debug__:
    sys.exit("Please run with assertions enabled.")
OUT = Path(__file__).resolve().parents[1] / 'data'
OUT.mkdir(exist_ok=True)
EXCEPTIONS = (2, 5, 6, 9, 36, 45, 72, 81, 108)

def boundary(k):
    return 6 * ((9*k*k - 29*k + 72)//36 - (k in EXCEPTIONS))

def cost(L, h):
    if h == 0:
        return 1
    return 3**h * sum(comb(L, s) for s in range(1, min(L, h)+1))

def cycles(L):
    return Q(3 * 2**(L-2), 2*L)

def majorant(g, q):
    return cycles(g)*(1+3*q)**(g+1)/((1-3*q)*(1-4*q*q*(1+3*q)**2))

def falling(N, k, L, h):
    if h > k-L:
        return Q(0)
    return Q(comb(k-L,h), comb(N-2*k-L,h))

def local_bounds():
    # The two connected bounds are for the first excluded order. They
    # decrease as N increases. Retain the exact falling-factorial ratios.
    tests = []
    for k in range(4, 20):
        B = boundary(k)
        N = B + 6
        assert N >= 4*k-1
        q = falling(N,k,4,1)
        assert q <= Q(1,10) and N*q**4 <= Q(1,250)
        if k >= 8:
            u = falling(B,k,8,1)
            assert B >= 4*k-1 and u <= Q(1,30) and B*u**4 <= Q(1,250)
        E = []
        for L in range(4,k+1,2):
            def p(h):
                return falling(N,k,L,h)
            e = 2*p(1)
            e += sum(cost(L,h)*p(h) for h in range(2,k-L+1))
            e += 3*sum(cost(L,h)*p(h+1) for h in range(1,k-L))
            E.append(e)
        def r(h):
            return falling(N,k,4,h)
        D = 2*r(1) + 10*r(2)
        D += sum(cost(4,h)*r(h) for h in range(3,k-3))
        for L in range(6,k+1,2):
            D += cycles(L)*sum(cost(L,h)*r(L-4+h) for h in range(k-L+1))
        tests.append((k,max(E),D))
    for idx,limit in ((1,Q(87,100)), (2,Q(32,100))):
        value,k = max((row[idx],row[0]) for row in tests)
        assert value < limit
        print("Local maximum",("","E","D")[idx],value,"at k =",k)
    # For k >= 20, N >= 5 k^2 / 4.
    assert Q(5,4)/(Q(5,4)-Q(3,20))**4/400 < Q(1,250)
    assert 32**2-5*232 < 0
    q = Q(1,22)
    z = 3*q
    s = Q(15,22)
    assert 1+s+s*s/2+s**3/(6*(1-s/4)) < 2
    assert (1+z)/(1-z)-s+2*q < Q(87,100)
    D = 2*q+10*q*q+((1+z)**4-1)/(1-z)-4*z-10*z*z
    D += 4*q*q*(1+z)**6/((1-z)*(1-4*q*q*(1+z)**2))
    assert D < Q(18,100)
    # All k. Costs per connected component and mixed terms.
    q = Q(1,10)
    M = Q(35,1000)
    assert majorant(4,q)/250 + q**4/(1-4*q*q) < M
    assert Q(87,100) + (Q(121,100)+Q(87,100))*M/(1-M) + q*q < 1
    assert Q(32,100) + Q(3,100) + Q(34,10)*M/(1-M) < Q(1,2)
    q = Q(1,30)
    assert majorant(8,q) < 32
    assert 32*q**4/250 + q**4/(1-4*q*q) < Q(1,1000)
    assert 32/(1-q*q)/(1-Q(1,1000)) < 40
    # Derive the complete-block polynomial by substitution. Each term is
    # p_i y^i (1-y)^(9-3i) (1+y)^3.
    p = (1,6,6,2)
    F = [0]*13
    for i in range(4):
        for l in range(10-3*i):
            for j in range(4):
                F[i+l+j] += p[i]*(-1)**l*comb(9-3*i,l)*comb(3,j)
    assert F == [1,0,0,0,9,6,-16,12,21,-16,-6,6,-1]
    def at(poly,q):
        return sum(a*q**i for i,a in enumerate(poly))
    g = list(map(abs,F[4:]))
    assert at(g,Q(1,10))/6 < Q(17,10)
    assert at([max(0,-v) for v in F[4:]],Q(1,10))/6 < Q(3,100)
    square = [0]*17
    for i,a in enumerate(g):
        for j,b in enumerate(g):
            square[i+j] += a*b
    q = Q(1,100)
    assert at(g[4:],q) < 24 and at(square[2:],q) < 360 and at(g,q) < 10
    assert Q(10,6)**3/6/(1-Q(10,6000)) < 1
    assert Q(1,1)/(Q(5,4)*125-3) < q
    assert Q(5,4)/(Q(5,4)-Q(3,125))**4/125**2 < Q(1,1000)
    print("Cubic component bounds and remainder estimates passed.")

PERMS = {
    15: [4,6,11,7,9,14,10,12,2,13,0,5,1,3,8],
    17: [14,6,12,7,0,15,13,11,2,4,1,5,16,9,3,10,8],
    18: [14,16,10,8,11,2,13,15,1,17,7,0,9,3,5,12,4,6],
    23: [7,20,22,12,1,21,14,19,15,3,6,8,16,18,2,5,0,9,4,10,17,13,11]
}

def blocks():
    for t,perm in PERMS.items():
        assert sorted(perm)==list(range(t))
        rows = [{i,(i+1)%t,perm[i]} for i in range(t)]
        assert all(len(row)==3 for row in rows)
        assert all(len(a&b)<=1 for a,b in combinations(rows,2))
        for a,b,c in combinations(rows,3):
            if a&b and b&c and c&a:
                assert a&b&c
    assert all(boundary(k)//2-1==t for k,t in [(7,23),(8,32),(9,41),(10,53)])
    bases = [(15,15,17),(15,17,18),(15,15,23),(15,18,23),(18,18,23)]
    assert [sum(group) for group in bases] == list(range(47,60,3))
    assert all(t in PERMS for group in bases for t in group)
    print("Four cubic blocks of girth at least eight and all base sizes verified.")

def small_witness(k):
    # Subdivide the (0,0) edge twice. Enumerate by the left subset.
    m = boundary(k)//2-1
    rows = [(1<<i) | (1<<((i+1)%m)) | (1<<((i+3)%m)) for i in range(m)]
    rows[0] ^= 1
    rows[0] |= 1<<m
    rows.append((1<<m)|1)
    assert sorted(r.bit_count() for r in rows)==[2]+[3]*m
    assert sorted(sum(r>>j&1 for r in rows) for j in range(m+1))==[2]+[3]*m
    total = 0
    for j in range(k+1):
        for S in combinations(rows,j):
            mask = 0
            for r in S:
                mask |= r
            total += comb(m+1-mask.bit_count(), k-j)
    return total

def regular(N,k):
    n=N//6
    r=[1]
    for j in range(1,k+1):
        v=sum(((n+1)*i-j)*p*r[j-i] for i,p in enumerate((0,6,6,2)) if 1<=i<=j)
        assert v%j==0
        r.append(v//j)
    return r[k]

def shifted(N,k):
    A = N-3*k+1
    w = [1]
    for j in range(1,k+1):
        v = (A+4-2*j)*w[-1]
        if j>=2:
            v += (3*A+N+j-2)*w[-2]
        if j>=3:
            v += 2*(A+N+j-4)*w[-3]
        assert v%j==0
        w.append(v//j)
    return w[::-1]

def delta(N,k):
    w=shifted(N,k)
    return w[0]+w[2]-regular(N,k)

def finite():
    assert boundary(2)==0 and boundary(3)==6
    assert all(boundary(k)>0 and 6*boundary(k)>9*k*k-29*k for k in range(4,125))
    rows=0
    zeros=0
    with (OUT/'cubic.csv').open('w',newline='') as a, (OUT/'differences.csv').open('w',newline='') as b:
        summary=writer(a,lineterminator='\n')
        newton=writer(b,lineterminator='\n')
        summary.writerow(['k','B','witness_gap_upper','first_excluded','universal_gap_lower'])
        newton.writerow(['k','origin','step','difference_order','integer'])
        for k in range(4,125):
            B=boundary(k)
            v=[delta(B+6+6*j,k) for j in range(k+1)]
            assert v[0]>0
            if k<=6:
                gap=small_witness(k)-regular(B,k)
                assert gap=={4:-5,5:-86,6:-1681}[k]
            elif k==7:
                gap=delta(B,k)
            else:
                gap=delta(B,k)+40*B*shifted(B,k)[8]
            assert gap<0
            summary.writerow([k,B,gap,B+6,v[0]])
            for i in range(k+1):
                assert v[0]>=0
                rows+=1
                zeros+=int(v[0]==0)
                newton.writerow([k,B+6,6,i,v[0]])
                v=[b-a for a,b in zip(v,v[1:])]
    assert rows==7865
    print(rows,"Newton coefficients checked,",zeros,"zeros. Strict witnesses for k = 4,...,124.")
    residues = [(81*k*k-261*k+652)%324 for k in range(36)]
    assert min(residues)==4 and max(residues)==310
    print("Minimum lattice distances below and above the cubic quadratic:",Q(4,54),Q(14,54))


# Bivariate integer polynomials in u and v. The elimination uses 6N,
# so that multiplying each step by 6(k-j) keeps coefficients integral.
def add(*args):
    z={}
    for f in args:
        for e,w in f.items():
            z[e]=z.get(e,0)+w
    return {e:w for e,w in z.items() if w}

def mul(*args):
    z={(0,0):1}
    for f in args:
        if isinstance(f,int):
            z={e:f*w for e,w in z.items()} if f else {}
            continue
        t={}
        for (i,j),a in z.items():
            for (p,q),b in f.items():
                key=i+p,j+q
                t[key]=t.get(key,0)+a*b
        z={e:w for e,w in t.items() if w}
    return z

def coefficients(sign):
    k={(0,0):125,(1,0):1}
    M=add(mul(9,k,k),mul(-29,k),{(0,0):73+sign,(0,1):6*sign})
    # Form is multiplied by 24 * 6^3. M = 6N.
    scale=24*6**3
    def term(p,q,r=0,other=None):
        factor,rem=divmod(scale*p,q*6**r)
        assert rem==0
        return mul(factor,*([M]*r if other is None else other))
    pair=(M,add(M,{(0,0):-36}))
    c=[{} for _ in range(17)]
    c[2]=term(sign,1)
    c[4]=term(-3*sign,2,1)
    c[5]=term(-sign,1,1)
    c[6]=term(8*sign,3,1)
    c[7]=term(-2*sign,1,1)
    c[8]=add(term(-9*sign,8,2,pair),term(-4 if sign>0 else -44,1,1))
    c[9]=term(-3*sign,2,2,pair)
    c[10]=term(-5,1,2)
    c[12]=term(-1,1,3)
    for j in range(2,14):
        def lin(a,b,d):
            return add(mul(a,M),mul(6*b,k),{(0,0):6*d})
        for m in range(j+1,17):
            c[m]=mul(c[m],lin(0,1,-j))
        c[j+1]=add(c[j+1],mul(c[j],lin(1,-5,2*j+5)))
        c[j+2]=add(c[j+2],mul(c[j],lin(4,-8,1-j)))
        c[j+3]=add(c[j+3],mul(c[j],lin(4,-4,-2*j-6)))
        c[j]={}
    return c[14:]

def infinite():
    with (OUT/'polynomials.csv').open('w',newline='') as f:
        table=writer(f,lineterminator='\n')
        table.writerow(['case','W_index','u_degree','v_or_z_degree','coefficient'])
        for name,sign in [('exclusion',1),('witness',-1)]:
            for which,P in enumerate(coefficients(sign),start=14):
                assert max(j for i,j in P)==12
                if sign<0:
                    # Multiply by (1+z)^12 after v = 6z/(1+z).
                    P=add(*({(i,j+h):a*6**j*comb(12-j,h) for h in range(13-j)}
                            for (i,j),a in P.items()))
                assert len(P)==(167 if sign>0 else 299)
                assert P[0,0]>0 and min(P.values())>0
                print(name,which,"degrees",max(i for i,j in P),max(j for i,j in P),
                      "positive coefficients",len(P))
                for (i,j),a in sorted(P.items()):
                    table.writerow([name,which,i,j,a])

if __name__=="__main__":
    local_bounds()
    blocks()
    finite()
    infinite()
