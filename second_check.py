# Second check of the main numbers in the paper "Welsh's log-concavity inequality for chromatic
# polynomials fails for bipartite and for planar graphs".
# Other methods than in verify.py, and no code in common with it. Python 3, no other packages, less than a minute.
#   Tubes:   colour the rings one after the other instead of the vertices.
#   k = 3:   another exact formula for the mean number of 3-colourings, explained below.
#   k >= 5:  another formula for S(a,b), with signs, and the pattern of independent sets found by trying all sets.
# With numbers after the name of the program it also prints the shares of matchings for larger N that the paper mentions:
#   python3 second_check.py 300 400       (about two minutes in all)
import json, os, sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import factorial, isqrt

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "numbers.json")) as file:
    data = json.load(file)

def need(condition, message):
    if not condition:
        raise SystemExit("ERROR: " + message)
    print("ok  " + message, flush=True)

# ---- tubes -------------------------------------------------------------------------------------------------
# A ring gets one of q colours at each place, neighbours on the ring differ. Rings that differ only by the names of
# the colours can be continued in the same number of ways, so one of them stands for all.
def standard(ring):
    names = {}
    return tuple(names.setdefault(c, len(names)) for c in ring)

def tube_colourings(L, R, q):
    kinds = [()]
    for place in range(L):
        kinds = [k + (c,) for k in kinds for c in range(min(q, max(k, default=-1) + 2)) if not k or c != k[-1]]
    kinds = [k for k in kinds if k[0] != k[-1]]
    following = {}
    for above in kinds:
        # place c of the next ring touches places c and c+1 of the ring above and place c-1 of its own ring
        partial = [()]
        for c in range(L):
            free = [x for x in range(q) if x != above[c] and x != above[(c + 1) % L]]
            partial = [p + (x,) for p in partial for x in free if not p or x != p[-1]]
        following[above] = Counter(standard(p) for p in partial if p[0] != p[-1])
    ways = {k: 1 for k in kinds}                       # ways to colour the rings below a ring of this kind
    for ring in range(R - 1):
        ways = {k: sum(n * ways[f] for f, n in following[k].items()) for k in kinds}
    total = 0
    for k in kinds:
        names = 1
        for i in range(max(k) + 1):
            names *= q - i
        total += names * ways[k]
    return total

for item in data["tubes"]:
    found = [tube_colourings(item["ring"], item["rings"], q) for q in (3, 4, 5)]
    need(found == item["P(3),P(4),P(5)"] and found[1] ** 2 < found[0] * found[2],
         "T(%d,%d): the same three numbers, P(4)^2 < P(3)P(5)" % (item["ring"], item["rings"]))

# ---- k = 3 -------------------------------------------------------------------------------------------------
# The mean of P(3) is  S(d/dx) S(Jx) / M!  with S = ((x^3+y^3+z^3)(x^4+y^4+z^4))^N, M = 7N, and J the matrix that
# replaces each unknown by the sum of the other two. J doubles s = x+y+z and changes the sign of u = x+wy+w^2z and of
# v = x+w^2y+wz, where w is a cube root of 1. Written in s, u, v:
#   243 (x^3+y^3+z^3)(x^4+y^4+z^4) = (s^3 + 6suv + u^3 + v^3)(s^4 + 12s^2uv + 4su^3 + 4sv^3 + 6u^2v^2).
# If C(a,b,c) are the coefficients of the N-th power of the right side, the mean is
#   3^M / (243^(2N) M!)  times the sum of  (-1)^(b+c) 2^a a! b! c! C(a,b,c)^2  over a+b+c = M.
def mean_by_eigenvectors(N):
    M = 7 * N
    first = {(0, 0): 1, (1, 1): 6, (3, 0): 1, (0, 3): 1}
    second = {(0, 0): 1, (1, 1): 12, (3, 0): 4, (0, 3): 4, (2, 2): 6}
    form = Counter()
    for (b, c), p in first.items():
        for (d, e), r in second.items():
            form[b + d, c + e] += p * r
    del form[0, 0]
    fact = [1]
    for i in range(1, M + 1):
        fact.append(fact[-1] * i)
    C = [{0: 1}]                                       # C[d][b] = coefficient of u^b v^(d-b), stored for b <= d-b
    total = 2 ** M * fact[M]
    for d in range(1, M + 1):
        line, part = {}, 0
        for b in range(d // 2 + 1):
            c = d - b
            if (c - b) % 3 == 0:
                value = 0
                for (x, y), weight in form.items():
                    if x <= b and y <= c:
                        e = d - x - y
                        value += ((N + 1) * (x + y) - d) * weight * C[e].get(min(b - x, c - y), 0)
                if value % d:
                    raise SystemExit("ERROR: division with a remainder")
                line[b] = value // d
                part += (1 if b == c else 2) * fact[b] * fact[c] * line[b] ** 2
        C.append(line)
        total += (-1) ** d * 2 ** (M - d) * fact[M - d] * part
    return Fraction(3 ** M * total, 243 ** (2 * N) * fact[M])

need(mean_by_eigenvectors(1) == Fraction(96, 5), "N = 1: mean 96/5")
N = data["bipartite"]["N"]
mean = mean_by_eigenvectors(N)
need(mean == Fraction(int(data["bipartite"]["numerator"]), int(data["bipartite"]["denominator"])), "N = %d: the same mean" % N)
need(mean.numerator ** 2 * 64 ** N < 2 * 2187 ** N * mean.denominator ** 2, "N = %d: mean^2 < 2 (2187/64)^N" % N)

# At most this share of the matchings gives a graph with P(3)^2 >= P(2)P(4), by Markov's inequality: mean / root of 2 (2187/64)^N.
for N in map(int, sys.argv[1:]):
    share = mean_by_eigenvectors(N) ** 2 / (2 * Fraction(2187, 64) ** N)
    thousandths = isqrt(int(share * 10 ** 6)) + 1
    print("    N = %d: at most %d of 1000 matchings do not give an example" % (N, thousandths), flush=True)

# ---- k >= 5 ------------------------------------------------------------------------------------------------
# The generating function of one colour is e^(A1+A2+A3) - e^A1 - e^A2 - e^A3 + e^(A1+B1) + e^(A2+B2) + e^(A3+B3). So P(q)
# is a sum with signs over t colours of the first kind, y_i of the second and z_i of the third, t + all y + all z = q.
def signed_formula(q, a, b):
    total = 0
    for y in triples(q):
        for z in triples(q - sum(y)):
            t = q - sum(y) - sum(z)
            term = factorial(q) // factorial(t)
            for i in range(3):
                term //= factorial(y[i]) * factorial(z[i])
            for i in range(3):
                term *= z[i] ** b * (t + y[i] + z[i]) ** a
            total += -term if sum(y) % 2 else term
    return total

def triples(top):
    return [(i, j, l) for i in range(top + 1) for j in range(top + 1 - i) for l in range(top + 1 - i - j)]

for item in data["suns"]:
    k = item["k"]
    found = [signed_formula(q, item["a"], item["b"]) for q in (k - 1, k, k + 1)]
    need([str(x) for x in found] == item["P(k-1),P(k),P(k+1)"] and found[1] ** 2 < found[0] * found[2],
         "k = %d: the same three numbers for S(%d,%d)" % (k, item["a"], item["b"]))

# Pattern: groups 0,1,2 = B1,B2,B3 and 3,4,5 = A1,A2,A3. Independent sets of groups by trying all 64 sets.
joined = {(0, 1), (0, 2), (1, 2)} | {(j, 3 + i) for i in range(3) for j in range(3) if i != j}
independent = [set(c) for r in range(7) for c in combinations(range(6), r) if not any((u, v) in joined for u in c for v in c)]
largest = [s for s in independent if not any(s < t for t in independent)]
need(len(independent) == 14 and sorted(map(sorted, largest)) == [[0, 3], [1, 4], [2, 5], [3, 4, 5]],
     "14 independent sets of groups, 4 of them maximal")

def best_product(q, a, b):
    best = 0
    def share(i, left, sizes):
        nonlocal best
        if i == 3:
            full = [n + (left if g in largest[3] else 0) for g, n in enumerate(sizes)]
            value = 1
            for g in range(6):
                value *= full[g] ** (b if g < 3 else a)
            best = max(best, value)
            return
        for n in range(left + 1):
            share(i + 1, left - n, [m + (n if g in largest[i] else 0) for g, m in enumerate(sizes)])
    share(0, q, [0] * 6)
    return best

largest.sort(key=len)
for k in range(5, 17):
    m, d = 1 + (k - 5) // 3, 1 + (k - 5) % 3           # k = 3m + d + 1
    s = m + d
    a, b = next((a, b) for a in range(1, 99) for b in range(1, 4 * a)
                if (s + 1) ** (2 * a) * m ** b < s ** (2 * a) * (m + 1) ** b
                and (m + 1) ** b * (s - 1) ** (2 * a) < m ** b * s ** (2 * a))
    if best_product(k, a, b) ** 2 >= best_product(k - 1, a, b) * best_product(k + 1, a, b):
        raise SystemExit("ERROR: k = %d" % k)
need(True, "g(k)^2 < g(k-1) g(k+1) for k = 5..16 and one choice of a, b each")
print("CONFIRMED")
