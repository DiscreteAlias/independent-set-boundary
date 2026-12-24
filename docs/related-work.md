# Related work and attribution

[Main results](../README.md) · [Manuscript and bibliography](Independent-Set-Boundary.pdf) · [Verification](verification.md)

The problem fixes a vertex count $N$ divisible by $2d$ and compares a balanced $d$-regular bipartite graph with a balanced graph of maximum degree at most $d$ having exactly one fewer edge. The two graphs are chosen independently. The central quantity is the last admissible order where a regular graph can tie or win at a prescribed set size.

## The regular maximum and the deficient minimum

Kahn proposed the coefficientwise regular maximum. [Davies, Jenssen and Perkins](https://arxiv.org/abs/2004.06695), Theorem 3, prove that maximum at sufficiently large orders for fixed degree, with strictness away from the optimizer for $4\le k\le N/2$. Their Lemma 6 and Theorem 7 use the short-cycle deficit. Their Theorem 16 treats a different lower-bound problem for regular graphs under girth and strict optimality hypotheses.

[Mani and Mittal](https://hexagonmath.org/pdf/2612.02552v1), Theorems 1.1 and 1.2, give the all-order regular upper bound and a coefficientwise upper bound for graphs under a degree cap with enough edges. The second side of our comparison requires a **lower** bound on *every* deficient graph. Proposition 10 proves this in the range $N\ge\gamma k^2$ for each fixed $\gamma>0$ and all sufficiently large $k$. It also characterizes equality and gives constructions whose normalized error is $O(k^{-4})$. The cubic proof supplies explicit estimates.

## Tree factors and cycles

- [Csikvári](https://arxiv.org/abs/1612.01295), Theorem 8.1, gives the same regular-tree factor at positive activity. See also [Ruozzi](https://arxiv.org/abs/1202.6035), Corollary 4.2 and Section 4.2. A bound on a generating function at positive arguments need not imply the bound on each coefficient.
- [Watanabe and Fukumizu](https://arxiv.org/abs/0903.4527), Theorem 1, supply the full-vertex loop identity. [Chandrasekaran et al.](https://doi.org/10.1137/090767145), Section 2.2, give the independent-set moments. For the effect of prescribed vertices on the expansion, see [Mori](https://arxiv.org/abs/1309.6550), Lemmas 14 and 15. Section 2 of the manuscript gives the substitutions and the two defect weights.
- [Friedland, Krop and Markström](https://doi.org/10.37236/834), Lemma 8.2, give the sharp square count. [Brinkmann, Goedgebeur and McKay](https://arxiv.org/abs/2101.00943), Table 1 and Lemma 2.5, establish the existence of suitable cubic graphs at the orders used for the four construction blocks. The manuscript supplies permutations for direct checking.

## The matching boundary

The [matching problem](https://github.com/DiscreteAlias/matching-boundary/tree/3cacabb6ee390ad40765c2e793a7b4c9cdca06c8) fixes the number of edges and allows variable part sizes. The [general matching theorem](https://github.com/DiscreteAlias/matching-boundary/blob/3cacabb6ee390ad40765c2e793a7b4c9cdca06c8/universal/docs/Universal-Period-Audit.tex) is a precedent for the question about last orders, strict rounding, residual periods and the local modification of high-girth witnesses.

In degree two the [earlier exact matching result](https://github.com/DiscreteAlias/matching-boundary/blob/3cacabb6ee390ad40765c2e793a7b4c9cdca06c8/degree-two/docs/Degree-Two-Clock.tex) directly implies Theorem 3. An even cycle is its own line graph, and a path on $m$ vertices is the line graph of a path on $m+1$ vertices. The older exclusion and witnesses give $B_2(k)=4\lfloor N_2(k)/4\rfloor$. The formulas differ only at $k=5$. Section 7 also supplies a direct argument. The degree-two extremal shapes follow from Theorems 2.2 and 3.8 of Friedland, Krop and Markström.

For $d\ge3$ a line graph of a $d$-regular graph contains a triangle. Conversely a bipartite $d$-regular graph contains an induced claw and cannot be a line graph. The cubic and higher-degree comparisons therefore require a different argument. The formal verification in the matching repository applies to its matching theorems.

## Scope of the claim

The proposed first two cubic terms and the use of language models are credited in the manuscript. The results here concern the exact cubic boundary, the eventual boundary and period for each fixed degree on the stated grid, and the signed correction to the reference transition. The paper leaves open the explicit onset for each $d\ge4$ and the extension to all even orders. For the related square-maximization question outside the grid see [Wanless](https://doi.org/10.1016/S0012-365X(99)00048-5), Section 4.
