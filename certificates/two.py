"""Degree two. Check two integer orders per k and two polynomial identities."""
from pathlib import Path
from math import comb
import csv
import sys

if not __debug__:
    sys.exit("Run with assertions enabled.")
OUT=Path(__file__).resolve().parents[1]/"data"
OUT.mkdir(exist_ok=True)
EXCEPTIONS=(2,5,8,11,21,24,37)

def answer(k):
    return 4*((k*k+3*k+9)//16-(k in EXCEPTIONS))

def cycle(n,k):
    if k<0 or 2*k>n:
        return 0
    return n*comb(n-k,k)//(n-k)

def gap(n,k):
    assert n%4==0 and n>=8
    m=n//4
    r=sum(comb(m,b)*comb(m-b,k-2*b)*2**b*4**(k-2*b)
          for b in range(max(0,k-m),min(m,k//2)+1))
    return cycle(n-2,k)+2*cycle(n-2,k-1)-r

def small():
    assert answer(2)==0 and answer(3)==4
    assert [k for k in range(16) if (k*k+3*k+10)%16==0]==[6,7]
    with (OUT/'two.csv').open('w',newline='') as f:
        table=csv.writer(f,lineterminator='\n')
        table.writerow(['k','B','gap','next_order','next_gap'])
        for k in range(4,40):
            n=answer(k)
            assert n+4>2*k
            a,b=gap(n,k),gap(n+4,k)
            assert a<=0<b
            assert (a==0)==(k<=5)
            table.writerow([k,n,a,n+4,b])
    print("All 36 boundary pairs passed, with ties only at 4 and 5 in this range.")

# Integer polynomials in u = k - start, in ascending coefficient order.
def add(*terms):
    v=[0]*max(map(len,terms))
    for term in terms:
        for j,a in enumerate(term):
            v[j]+=a
    while len(v)>1 and not v[-1]:
        v.pop()
    return v

def mul(*terms):
    a=[1]
    for b in terms:
        if isinstance(b,int):
            b=[b]
        c=[0]*(len(a)+len(b)-1)
        for i,v in enumerate(a):
            for j,w in enumerate(b):
                c[i+j]+=v*w
        a=c
    return a

def large(start,constant):
    # 4N = k^2+3k+constant. Write T1 = A/B and T2/T1 = C/D.
    k=[start,1]
    M=add(mul(k,k),mul(3,k),[constant])
    def L(a):
        return add(M,[-4*a])
    def R(a):
        return add(L(a),mul(-4,k))
    def K(a):
        return add(k,[-a])
    # T1=N/4*(N-8)/(N-4) * (k-2)(k-3)/((N-k-3)(N-k-4))
    A=mul(M,L(8),K(2),K(3))
    B=mul(L(4),R(3),R(4))
    C=mul(8,L(4),L(16),K(4),K(5),K(6),K(7))
    D=mul(L(8),R(5),R(6),R(7),R(8))
    if constant==10:
        # 1 - T1 - T2/T1.
        num=add(mul(B,D),mul(-1,A,D),mul(-1,B,C))
    else:
        # T1 + T2 - 1.
        num=add(mul(A,D),mul(A,C),mul(-1,B,D))
    den=mul(B,D)
    assert min(num)>0 and min(den)>0
    print("k >=",start,"numerator and denominator degrees",len(num)-1,len(den)-1)
    print("Positive numerator in ascending order",num)
    print("Positive denominator in ascending order",den)

if __name__=="__main__":
    small()
    large(8,10)
    large(40,8)
