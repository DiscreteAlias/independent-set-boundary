# The independent-set boundary

How far can a regular bipartite graph compete in the number of independent sets of size $k$ against a graph with one fewer edge?

[Manuscript (PDF)](docs/Independent-Set-Boundary.pdf) · [LaTeX source](docs/Independent-Set-Boundary.tex) · [Verification](docs/verification.md) · [Related work](docs/related-work.md)

Let $i_k(H)$ count the independent $k$-vertex sets of $H$. Fix integers $d,k\ge 2$. At each positive order $N$ divisible by $2d$, compare two finite simple bipartite graphs on $N$ **vertices**, with both parts of size $N/2$.

- $R$ is $d$-regular.
- $G$ has maximum degree at most $d$ and exactly $dN/2-1$ edges. One vertex on each side has degree $d-1$. All others have degree $d$.

The graphs can be disconnected and are chosen independently. Deleting an edge from $R$ preserves all its independent sets. A different graph $G$ with one fewer edge can have fewer of them.

Write $B_d(k)$ for the **largest admissible order** at which some pair satisfies $i_k(G)\le i_k(R)$. Ties count. Set $B_d(k)=0$ when no order qualifies.

## The exact cubic boundary

For every $k\ge2$, the answer in degree three is

$$
B_3(k)=6\left\lfloor\frac{9k^2-29k+72}{36}\right\rfloor
$$

except at the following nine indices, where the answer is six smaller.

| $k$ | 2 | 5 | 6 | 9 | 36 | 45 | 72 | 81 | 108 |
|---|---|---|---|---|---|---|---|---|---|
| $B_3(k)$ | 0 | 18 | 30 | 84 | 1,776 | 2,826 | 7,434 | 9,456 | 16,980 |

For every $k\ge4$ some pair at the boundary satisfies $i_k(G)<i_k(R)$. At **every larger admissible order**, every pair satisfies $i_k(G)>i_k(R)$. The floor holds permanently from $k=109$. Subtracting $(9k^2-29k)/6$ leaves a sequence of least eventual period $36$.

For example, at $k=108$ there is a strict witness on 16,980 vertices. At 16,986 vertices every regular graph loses, even a union of copies of $K_{3,3}$. Figure 1 compares that last exception with $k=117$ in the next close residue class.

- [Finite witness and exclusion bounds](data/cubic.csv) · [Forward differences](data/differences.csv)
- [Six polynomials for the infinite range](data/polynomials.csv) · [Cubic checker](certificates/cubic.py) · [Second arithmetic check](certificates/crosscheck.py)

## Every fixed degree

For each fixed $d\ge2$ and all sufficiently large $k$, the boundary is the greatest multiple of $2d$ **strictly below** the rational quadratic $P_d(k)=ak^2+bk+c$, where

$$
a=\frac{d(d-1)^2}{8},\qquad b=-5a+\frac{2(d+1)}3,
$$

$$
c=6a+\frac{7d-5}3+\frac{68-52d(d-1)}{9d(d-1)^2}.
$$

There is a strict witness at this order. The starting index can depend on $d$. Section 6 gives the least eventual period of $B_d(k)-ak^2-bk$ in every degree.

| Degree | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| Least period | 16 | 36 | 48 | 5 | 144 | 84 | 16 |

### Why the strict rounding matters

Theorem 12 locates the real zeros of the reference difference near the transition at $P_d(k)+e_d/k+O_d(k^{-2})$. The coefficient $e_d$ is negative in every degree. In degree two the quadratic lands exactly on the grid for $k\equiv6,7\pmod{16}$. The sign excludes that grid point for large $k$.

For cubic graphs the closest distance from the quadratic to the grid below is $2/27$. The displacement $-2012/(243k)$ explains why a correction can still matter near $k=108$. The proof of the nine exceptions uses exact signs.

- [Transformed series](certificates/expansion.py) · [Original activity variable](certificates/original.py) · [Symbolic output](data/expansion.txt)

## The degree-two case

Taking line graphs in the [degree-two matching theorem](https://github.com/DiscreteAlias/matching-boundary/blob/3cacabb6ee390ad40765c2e793a7b4c9cdca06c8/degree-two/docs/Degree-Two-Clock.tex) gives the exact answer here. Restricting the allowed orders changes only $k=5$, from ten to eight. Section 7 also gives a direct proof.

$$
B_2(k)=4\left\lfloor\frac{k^2+3k+9}{16}\right\rfloor
$$

Subtract four at $k=2,5,8,11,21,24,37$. The floor is permanent from $k=38$. There are only ties at the boundary for $k=3,4,5$ and strict witnesses for every $k\ge6$.

[Degree-two checker](certificates/two.py) · [Endpoint comparisons](data/two.csv) · [Polynomial certificates](data/two.txt)

## What drives the comparison

The missing edge gives $G$ one extra independent pair. Four-cycles are the first graph-dependent term that can compensate for this advantage on the regular side. A union of complete bipartite blocks maximizes the regular count. The central step is a lower bound that holds for **every** deficient graph. The proof groups selected edges around a shortest cycle and controls the signed error uniformly even when the length of that cycle grows with $k$.

The [matching boundary](https://github.com/DiscreteAlias/matching-boundary) fixes an edge count. Here the common size counts vertices. The line-graph reduction stops in degree two. Section 8 asks what happens at other even orders.

## Verification

From the repository root, with Python 3.10 or later and assertions enabled, run the finite checks using the standard library. For both symbolic derivations, install the pinned dependency in a virtual environment and run the full replay.

```bash
make check
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
make replay PYTHON=.venv/bin/python
```

The [verification guide](docs/verification.md) includes the equivalent Python commands, certificate counts, and PDF build instructions. The scripts check exact arithmetic and polynomial identities. The graph arguments and uniform error bounds are proved in the paper.

**Status.** Revised working manuscript, 24 December 2026. The paper describes the use of OpenAI language models. The results have not been formally verified in a proof assistant or independently peer reviewed.
