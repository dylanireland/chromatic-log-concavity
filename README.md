# Counting colorings: when one more color helps more than the one before

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.07342](https://hexagonmath.org/2612.07342).

The paper is [paper.tex](paper.tex): *Welsh's log-concavity inequality for chromatic polynomials fails for
bipartite and for planar graphs*.

## The question

Take a network of dots, some of them joined by lines (a graph). Color the dots so that joined dots never get
the same color, and let P(k) be the number of ways to do this with k colors. Each new color gives more ways.
One would expect that the gain gets smaller and smaller: P(k+1)/P(k) should be at most P(k)/P(k-1), which is
the same as

    P(k) x P(k) >= P(k-1) x P(k+1).

D. Welsh in the 1970s and, independently, F. Brenti in 1992 conjectured that this holds for every graph and
every k. P. Seymour disproved it in 1997 with graphs that have very many lines, at k = 6 [1]. S. Fadnavis
found failures for arbitrarily many colors, but those graphs also need more and more colors, and Fadnavis asked
for graphs that need only a bounded number of colors and still fail at larger and larger k [2].

## The answer

The inequality can fail at every k from 3 on, and graphs that need at most three colors are enough. For
k = 1 and k = 2 it always holds.

| k | Example | Lines per dot |
| --- | --- | --- |
| 3 | a graph with 880 dots that needs only two colors (bipartite) | at most 4 |
| 4 | a graph with 63 dots that can be drawn without crossings (planar) | at most 6 |
| 5 and more | Seymour's construction with groups of two different sizes | many |

The example for k = 3 is not written down. The paper proves that it exists: the average of P(3) over a large
class of such graphs is so small that at least one graph of the class must break the inequality.

## Found before this paper

Part of this was public twelve days earlier, and the first version of the paper did not know it. The repository
[FlareZ123/sniper](https://github.com/FlareZ123/sniper/tree/main/problems/sigma-log-concavity) contains, since
12 December 2026, a proof by the same method that the inequality can fail at k = 3 for bipartite graphs with at
most 4 lines per dot, a graph with 68 dots that needs three colors and fails at k = 4, and failures at every
larger k for graphs that need more and more colors. It also has Seymour's construction with groups of two different
sizes for k = 5. New in this paper are the graphs that can be drawn without crossings (k = 4), graphs that need only
three colors for every k from 7 on, and the smaller number 880 for k = 3.

## The example with 63 dots

Draw seven rings around each other, with nine dots on each ring. Join each dot to its two neighbors on the ring
and to two neighboring dots on the next ring, so that the space between two rings is filled with triangles.
This is a piece of the triangular lattice, rolled up to a tube. The numbers of colorings are

| Colors | Colorings |
| --- | ---: |
| 3 | 6 |
| 4 | 4607215512576 |
| 5 | 3559842014097289804069740 |

The fourth color multiplies the count by about 768 billion and the fifth by about 773 billion. So the gain
grows. That large pieces of this lattice should behave like this can be read off growth rates that physicists
have known since the work of R. J. Baxter [3, 4]. The paper adds graphs that are small enough to count exactly.

## Two questions from 1994

Instead of colorings one can count the ways to split the dots into j groups without a line inside a group.
These numbers are the coefficients of the sigma-polynomial of the graph. F. Brenti, G. F. Royle and
D. G. Wagner studied the graphs for which this polynomial has a zero that is not a real number [5]. They asked
whether there are only finitely many of them for each maximum degree (Question 6.3), and only finitely many on
each surface (Question 6.4). Both answers are no: there are infinitely many connected planar ones with maximum
degree 6, and infinitely many bipartite ones for every maximum degree from 4 on. (The bipartite ones of maximum
degree 4 were found first in the repository named above.)

The answer to Question 6.3 could also have been derived from Seymour's theorem. Question 6.2, on the density, was
answered by H. Zhao, R. Liu and X. Li in 2003 [6].

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and about half a minute. The last line has to be CONFIRMED.
The program builds the graph with 63 dots and a second one with 72, counts their colorings and compares. It
computes the average for k = 3 as an exact fraction, and it checks five examples for k = 5 to 9.
[numbers.json](numbers.json) has all numbers in full.

    python3 second_check.py

This repeats the main numbers with other methods and separately written code, also in about half a minute.

The programs check the computations, not the proofs. The proofs are in the paper.

## What stays open

- An explicit bipartite graph for k = 3, and any bipartite graph for some k from 4 on.
- The smallest examples. No graph with 10 or fewer dots breaks the inequality at a whole number k, by a
  computation of Tangle Network of 29 November 2026 [7].
- Whether there are infinitely many graphs of maximum degree 3 whose sigma-polynomial has a zero that is not real.

## Credits

The inequality for whole numbers k is meant everywhere here. For other arguments much smaller failures are
known: the cycle with six dots fails at 9/4 (LuminaBench [8], 26 November 2026; see also L. Eriksson [9]). They
belong to a question of M. Zhang and F. Dong [10], who also asked which graphs satisfy the inequality at all
whole numbers.

The proof for k = 3 uses a lower bound of P. Csikvári and Z. Lin [11]. The examples, the proofs, the programs
and the text were made with generative AI tools under the author's direction. The author takes full
responsibility for the contents.

1. P. Seymour, [Two chromatic polynomial conjectures](https://doi.org/10.1006/jctb.1997.1749), *J. Combin.
   Theory Ser. B* 70 (1997), 184-196.
2. S. Fadnavis, [On Brenti's conjecture about the log-concavity of the chromatic
   polynomial](https://arxiv.org/abs/1104.0707), *European J. Combin.* 33 (2012), 1842-1846.
3. R. J. Baxter, [q colourings of the triangular lattice](https://doi.org/10.1088/0305-4470/19/14/019),
   *J. Phys. A* 19 (1986), 2821-2839.
4. R. Shrock and S.-H. Tsai, [Ground state entropy of Potts antiferromagnets and the approach to the
   two-dimensional thermodynamic limit](https://arxiv.org/abs/cond-mat/9808057), *Phys. Rev. E* 58 (1998),
   4332-4339.
5. F. Brenti, G. F. Royle and D. G. Wagner, [Location of zeros of chromatic and related polynomials of
   graphs](https://doi.org/10.4153/CJM-1994-002-3), *Canad. J. Math.* 46 (1994), 55-80.
6. H. Zhao, R. Liu and X. Li, [The roots of sigma-polynomials](https://doi.org/10.1007/s11766-003-0029-y),
   *Appl. Math. J. Chinese Univ. Ser. B* 18 (2003), 230-234.
7. Tangle Network, [Claim screen of 29 November
   2026](https://github.com/tangle-network/agent-eval/tree/main/benchmarks/claim-screen/2026-11-29), entry
   2611.32465#4.
8. LuminaBench, [The real clique-number bound for chromatic polynomials of
   cycles](https://github.com/LuminaBench/solved-conjectures/tree/main/solves/chromatic-cycle-clique-bound), 2026.
9. L. Eriksson, [preprint on Problem 6 of Zhang and Dong](https://doi.org/10.5281/zenodo.24731707), Zenodo, 2026.
10. M. Zhang and F. Dong, [A sharp form of Welsh's log-concavity inequality for chromatic
    polynomials](https://arxiv.org/abs/2611.32465), 2026.
11. P. Csikvári and Z. Lin, [Sidorenko's conjecture, colorings and independent
    sets](https://arxiv.org/abs/1603.05888), *Electron. J. Combin.* 24 (2017), P1.2.

The paper has the complete list of references.

## License and citation

Programs: MIT License. Paper, text and data: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
