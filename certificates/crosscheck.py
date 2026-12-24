"""Second arithmetic route, using no imports from the primary checkers.

Compute forward differences by multiplying generating functions, and
verify the bivariate certificates by backward evaluation on a determining
grid. Check the degree-two tables by full finite scans. All inputs are local.
"""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path

if not __debug__:
    sys.exit("Run with assertions enabled.")
DATA=Path(__file__).resolve().parents[1]/"data"

def table(name):
    with (DATA/(name+'.csv')).open(newline='') as f:
        records=csv.reader(f)
        next(records)
        yield from records

def convolution(a,b,k):
    c=[0]*(k+1)
    for i,s in enumerate(a):
        if s:
            for j,v in enumerate(b[:k-i+1]):
                c[i+j]+=s*v
    return c

def power(a,m,k):
    result=[1]
    while m:
        if m&1:
            result=convolution(a,result,k)
        m//=2
        if m:
            a=convolution(a,a,k)
    return result

def kernel(A,M,k):
    # (1-y)^(-A) (1-y^2)^(-M)
    v=[comb(A+j-1,j) for j in range(k+1)]
    u=[comb(M+j//2-1,j//2) if j%2==0 else 0 for j in range(k+1)]
    return convolution(u,v,k)

def pair(n,k):
    w=convolution([1,2],kernel(n-3*k+1,n//2,k),k)
    reg=power([1,6,6,2],n//6,k)
    return w,reg

def check_newton():
    rows=iter(table('differences'))
    summary=iter(table('cubic'))
    points=0
    for k in range(4,125):
        trial=6*((81*k*k-261*k+652)//324)
        B=trial-6*(k in (5,6,9,36,45,72,81,108))
        N=B+6
        w,r=pair(N,k)
        left=convolution([1,0,1],w,k)
        right=r
        step=kernel(6,3,k)
        step[0]=0
        base=left[-1]-right[-1]
        for h in range(k+1):
            # A step multiplies the left summand by (1-y)^-6 (1-y^2)^-3,
            # and the right one by the polynomial of K3,3.
            actual=left[-1]-right[-1]
            assert list(map(int,next(rows)))==[k,N,6,h,actual]
            assert actual>=0 and (actual>0 or h>0)
            points+=1
            left=convolution(left,step,k)
            right=convolution([0,6,6,2],right,k)
        if k>=7:
            w,r=pair(B,k)
            upper=w[k]+w[k-2]-r[k]+(40*B*w[k-8] if k>=8 else 0)
        else:
            upper={4:-5,5:-86,6:-1681}[k]
        assert upper<0 and list(map(int,next(summary)))==[k,B,upper,N,base]
    assert points==7865 and not list(rows) and not list(summary)
    print("All",points,"Newton coefficients verified by multiplication in the series ring.")

def figure():
    for k,n,lo,hi in [(108,16986,2199,2623),(117,19980,-1971,-1608)]:
        assert n==6*((9*k*k-29*k+72)//36) and 4*n>=5*k**2
        w,r=pair(n,k)
        numer=w[k]+w[k-2]-r[k]
        left=Q(10**6*k*k*numer,w[k-2])
        right=left+Q(10**6*k*k*40*n*w[k-8],w[k-2])
        assert lo==left//1 and hi==-((-right)//1)
        print("Figure bounds, in thousandths of the displayed unit:",k,lo,hi)

def check_polys():
    polys=defaultdict(dict)
    for case,j,i,p,v in table("polynomials"):
        key=case,int(j)
        ij=int(i),int(p)
        assert ij not in polys[key] and int(v)>0
        polys[key][ij]=int(v)
    assert len(polys)==6
    count=0
    # Starting at index j the coefficient has order-degree p in N.
    # It is multiplied by (k-i) for the first j-2 steps. Each remaining
    # step increases the degree in u by at most two, in v by at most one.
    # Maxima of 2p + (j-2) + 2(14-j) and p + (14-j) are 24 and 12.
    for case in ('exclusion','witness'):
        for idx in (14,15,16):
            f=polys[case,idx]
            assert len(f)==(167 if case=='exclusion' else 299) and f[0,0]>0
            assert all(0<=i<=24 and 0<=j<=12 for i,j in f)
            for u in range(25):
                k=125+u
                p=Q(81*k*k-261*k+652,54)
                scale=24*6**3*prod(6*(k-j) for j in range(2,14))
                values=[0]*13
                for (i,j),v in f.items():
                    values[j]+=v*u**i
                for z in range(13):
                    if case=='exclusion':
                        N=p+Q(7,27)+z
                        factor=scale
                    else:
                        N=p-Q(2,27)-Q(6*z,1+z)
                        factor=scale*(1+z)**12
                    w=[Q(i==idx) for i in range(17)]
                    # Propagate basis data backwards, without manipulating
                    # a polynomial or eliminating any coefficient of a form.
                    A=N-3*k+1
                    for j in reversed(range(2,14)):
                        t=k-j
                        w[j]=((A+4-2*t)*w[j+1]+(3*A+N+t-2)*w[j+2]
                              +2*(A+N+t-4)*w[j+3])/t
                    T=w[2]-N/6*(9*w[4]+6*w[5]-16*w[6]+12*w[7])
                    T-=(N/6)*(N/6-1)/2*(81*w[8]+108*w[9])
                    E=4*N*w[8]+5*N*N*w[10]+N**3*w[12]
                    goal=T-E if case=='exclusion' else -T-E-40*N*w[8]
                    assert sum(v*z**j for j,v in enumerate(values))==factor*goal
                    count+=1
    print("All six polynomial identities verified at",count,"determining grid entries.")

def check_two():
    # Build each regular polynomial by adding one square. Compute cycle
    # counts by splitting at one vertex and using path binomials.
    def path(m,k):
        if k<0 or 2*k>m+1:
            return 0
        return comb(m+1-k,k)
    def cycle(m,k):
        return path(m-1,k)+path(m-3,k-1)
    rows=iter(table('two'))
    total=0
    for k in range(2,40):
        best=0
        gaps={}
        regular=[1]
        for n in range(4,4*k*k+1,4):
            regular=convolution([1,4,2],regular,k)
            value=path(4,k) if n==4 else cycle(n-2,k)+2*cycle(n-2,k-1)
            gap=value-regular[k]
            gaps[n]=gap
            if gap<=0:
                best=n
            total+=1
        if k>=4:
            assert list(map(int,next(rows)))==[k,best,gaps[best],best+4,gaps[best+4]]
        assert best==4*((k*k+3*k+8)//16 - (k in (2,5,8,11,21,24,37)))
    assert not list(rows) and total==20539
    print("Degree-two finite scan agrees at all 38 sizes,",total,"orders tested.")


def period_check():
    from math import gcd
    def works(d,p):
        # Multiplying the two conditions by 48d clears all denominators.
        m=48*d
        A=3*d*(d-1)**2
        return 2*A*p%m==0 and (A*p*(p-5)+16*(d+1)*p)%m==0
    samples=[]
    for d in range(2,10001):
        v=(d&-d).bit_length()-1
        q=3*(d>>v)//gcd(3,d+1)
        if v==0:
            p=q*(4 if d%4==3 else 1)
        else:
            p=q*(8 if v==4 else 2**max(4,v))
        assert works(d,p)
        # Test p divided by each prime divisor. Since periods form a
        # subgroup of Z, every proper divisor period would trigger this.
        m=p
        l=2
        while l*l<=m:
            if m%l==0:
                assert not works(d,p//l)
                while m%l==0:
                    m//=l
            l+=1
        if m>1:
            assert not works(d,p//m)
        if d in [2,3,4,5,16,17,32,48]:
            samples.append((d,p))
    print("Period formula checked for d = 2,...,10000. Examples",samples)

if __name__=='__main__':
    check_newton()
    figure()
    check_polys()
    check_two()
    period_check()
