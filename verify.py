# Checks the finite computations of the paper "Welsh's log-concavity inequality for chromatic
# polynomials fails for bipartite and for planar graphs". (The shares for N = 300 and 400 are in second_check.py.)
# Python 3, no other packages. Run:  python3 verify.py      (less than a minute)
# Words used below: a colouring gives every vertex one of q colours so that the two ends of each edge differ.
# P(q) is the number of colourings with q colours. The question is whether P(k)*P(k) < P(k-1)*P(k+1) can happen.
# Every inequality that a proof takes from this program is checked with whole numbers or exact fractions. Only the printed
# quotients are rounded.
import json, os, sys, time
from fractions import Fraction
from itertools import permutations, product
from math import comb, factorial, perm

START = time.time()
DATA = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "numbers.json")))

def check(ok, text):
    if not ok:
        print("ERROR:", text)
        sys.exit(1)
    print("ok   %5.1f s   %s" % (time.time() - START, text), flush=True)

# ---------------------------------------------------------------------------------------------------------
# Counting colourings of any graph.
# We count the ways to split the vertices into exactly j groups without an edge inside a group (j = 1..top).
# Vertices are added one after the other. We only remember the groups of those vertices that still have a
# neighbour to come, and how many groups there are in total.
def groupings(vertices, edges, top):
    place = {v: i for i, v in enumerate(vertices)}
    near = {v: set() for v in vertices}
    for u, v in edges:
        near[u].add(v)
        near[v].add(u)
    last = {v: max([place[w] for w in near[v]] + [place[v]]) for v in vertices}
    table = {((), 0): 1}                       # (groups of the remembered vertices, number of groups) -> ways
    seen = []                                  # the remembered vertices
    for i, v in enumerate(vertices):
        earlier = [seen.index(w) for w in near[v] if place[w] < i]
        now = seen + [v]
        keep = [k for k, w in enumerate(now) if last[w] > i]
        new = {}
        for (groups, j), ways in table.items():
            forbidden = {groups[k] for k in earlier}
            visible = set(groups)
            choices = [(g, j, 1) for g in visible if g not in forbidden]
            if j > len(visible):
                choices.append((-1, j, j - len(visible)))   # an old group none of whose vertices is remembered
            if j < top:
                choices.append((-1, j + 1, 1))              # a new group
            for g, jj, times in choices:
                full = groups + (g,)
                name = {}
                short = tuple(name.setdefault(full[k], len(name)) for k in keep)
                new[short, jj] = new.get((short, jj), 0) + ways * times
        table = new
        seen = [now[k] for k in keep]
    result = [0] * (top + 1)
    for (groups, j), ways in table.items():
        result[j] += ways
    return result

def colourings(groups, q):
    # j groups get j different colours in q(q-1)...(q-j+1) ways
    return sum(groups[j] * perm(q, j) for j in range(len(groups)))

# ---------------------------------------------------------------------------------------------------------
# Part 1. k = 4: planar graphs. The tube T(L,R) has R rings of L vertices with triangles between them.
def tube(L, R):
    vertices = [(r, c) for r in range(R) for c in range(L)]
    edges = set()
    for r, c in vertices:
        edges.add(((r, c), (r, (c + 1) % L)))
        if r + 1 < R:
            edges.add(((r, c), (r + 1, c)))
            edges.add(((r, c), (r + 1, (c - 1) % L)))
    return vertices, edges

def is_drawn_in_the_plane(vertices, edges):
    # Around each vertex we list its neighbours in the order of the drawing (rings inside each other). Walking along
    # the borders of the faces gives their number. Euler: vertices - edges + faces = 2 holds only without crossings.
    L = 1 + max(c for r, c in vertices)
    R = 1 + max(r for r, c in vertices)
    both = edges | {(v, u) for u, v in edges}
    around = {}
    for r, c in vertices:
        wish = [(r, (c + 1) % L), (r + 1, c), (r + 1, (c - 1) % L), (r, (c - 1) % L), (r - 1, c), (r - 1, (c + 1) % L)]
        around[r, c] = [w for w in wish if ((r, c), w) in both]
    if sum(len(x) for x in around.values()) != 2 * len(edges):
        return False
    todo = {(u, w) for u in vertices for w in around[u]}
    faces = 0
    while todo:
        first = step = next(iter(todo))
        faces += 1
        while True:
            todo.discard(step)
            u, w = step
            ring = around[w]
            step = (w, ring[(ring.index(u) + 1) % len(ring)])
            if step == first:
                break
    return len(vertices) - len(edges) + faces == 2

tubes = {}
for item in DATA["tubes"]:
    L, R = item["ring"], item["rings"]
    V, E = tube(L, R)
    degree = {v: 0 for v in V}
    for u, v in E:
        degree[u] += 1
        degree[v] += 1
    check(sorted(degree.values()) == [4] * (2 * L) + [6] * (L * (R - 2)) and len(V) == item["vertices"] and len(E) == item["edges"]
          and is_drawn_in_the_plane(V, E),
          "T(%d,%d) is planar, %d vertices, %d edges, %d vertices of degree 4 and the others of degree 6" % (L, R, len(V), len(E), 2 * L))
    a = groupings(V, E, 5)
    P = {q: colourings(a, q) for q in (2, 3, 4, 5)}
    check(P[2] == 0 and [P[3], P[4], P[5]] == item["P(3),P(4),P(5)"] and a[3:6] == item["a_3,a_4,a_5"],
          "T(%d,%d) has P(3) = %d, P(4) = %d, P(5) = %d" % (L, R, P[3], P[4], P[5]))
    check(P[4] ** 2 < P[3] * P[5] and "%.4f" % (P[3] * P[5] / P[4] ** 2) == item["quotient"],
          "so P(4)^2 < P(3)P(5), and P(3)P(5)/P(4)^2 = " + item["quotient"])
    tubes[R] = (a, P)
a, P = tubes[8]
check(a[4] ** 2 < a[3] * a[5], "T(9,8): a_4^2 < a_3 a_5 for the numbers a_j of splittings into j groups")
ratio = Fraction(P[3] * P[5], P[4] ** 2)
check(ratio > Fraction(141, 100) and ratio * Fraction(128, 135) > 1 and P[4] * 10 ** 13 < P[5]
      and Fraction(4, 5) * Fraction(141, 100) * (1 - Fraction(1, 10 ** 12)) > 1,
      "the inequalities used for any number of copies of T(9,8), each joined to the next by an edge")
V, E = tube(9, 8)
E = {((s, u), (s, v)) for s in (0, 1) for u, v in E} | {((0, (7, 0)), (1, (0, 0)))}
two = groupings([(s, v) for s in (0, 1) for v in V], E, 5)
check(all(q * colourings(two, q) == (q - 1) * P[q] ** 2 for q in (3, 4, 5)) and two[4] ** 2 < two[3] * two[5],
      "direct count for two copies, 144 vertices: a_4^2 < a_3 a_5")

# ---------------------------------------------------------------------------------------------------------
# Part 2. k = 3: random graphs with two sides. Each side has N vertices of degree 3 and N vertices of degree 4.
# So each side has M = 7N edge ends, and the ends of one side are matched with those of the other side at random.

# 2a. In a graph with two sides P(q) is at least q^n (1-1/q)^e. The paper proves it; here all graphs with 3+3 vertices.
fine = True
pairs = [(u, v) for u in range(3) for v in range(3, 6)]
for bits in range(1 << 9):
    E = [pairs[i] for i in range(9) if bits >> i & 1]
    g = groupings(list(range(6)), E, 6)
    for q in (2, 3, 4):
        fine = fine and colourings(g, q) * q ** len(E) >= q ** 6 * (q - 1) ** len(E)
check(fine, "lower bound q^n (1-1/q)^e for all 512 graphs with sides of 3 and 3 vertices, q = 2, 3, 4")

# 2b. The mean of P(3) over all matchings, by the formula of the paper.
# coefficients(form, N) gives the coefficients of the N-th power of a symmetric polynomial of degree 7 in x, y, z.
# With F = form^N we have  form * (x dF/dx) = N * F * (x d form/dx).  Comparing coefficients gives each coefficient of F
# from earlier ones. By symmetry only exponents i <= j <= l are stored.
def coefficients(form, N):
    M = 7 * N
    lead = form[0, 0, 7]
    others = [(p, q, r, c) for (p, q, r), c in form.items() if (p, q, r) != (0, 0, 7)]
    F = {}
    def get(i, j, l):
        if i > j: i, j = j, i
        if j > l: j, l = l, j
        if i > j: i, j = j, i
        return F.get((i, j), 0) if i >= 0 else 0
    F[0, 0] = lead ** N
    zero = [(q, c) for p, q, r, c in others if p == 0]
    for j in range(1, M // 2 + 1):              # row i = 0, with y in place of x
        s = sum(((N + 1) * q - j) * c * get(0, j - q, M - j + q) for q, c in zero)
        F[0, j], rest = divmod(s, lead * j)
        assert rest == 0
    for i in range(1, M // 3 + 1):
        for j in range(i, (M - i) // 2 + 1):
            l = M - i - j
            s = 0
            for p, q, r, c in others:
                s += ((N + 1) * p - i) * c * get(i - p, j - q, l + 7 - r)
            F[i, j], rest = divmod(s, lead * i)
            assert rest == 0
    return F

def times(f, g):
    h = {}
    for u, c in f.items():
        for v, d in g.items():
            w = tuple(s + t for s, t in zip(u, v))
            h[w] = h.get(w, 0) + c * d
    return h

def powers_of_unknowns(d):      # x^d + y^d + z^d
    return {(d, 0, 0): 1, (0, d, 0): 1, (0, 0, d): 1}

def powers_of_pairs(d):         # (y+z)^d + (x+z)^d + (x+y)^d
    h = {}
    for t in range(d + 1):
        for key in ((0, t, d - t), (t, 0, d - t), (t, d - t, 0)):
            h[key] = h.get(key, 0) + comb(d, t)
    return h

def mean_number_of_3_colourings(N):
    M = 7 * N
    S = coefficients(times(powers_of_unknowns(3), powers_of_unknowns(4)), N)
    R = coefficients(times(powers_of_pairs(3), powers_of_pairs(4)), N)
    f = [factorial(i) for i in range(M + 1)]
    total = 0
    for (i, j), s in S.items():
        l = M - i - j
        orders = 1 if i == l else 3 if i == j or j == l else 6
        total += orders * s * R[i, j] * f[i] * f[j] * f[l]
    return Fraction(total, f[M])

# N = 1: 4 vertices, 7 edge ends on each side, all 7! = 5040 matchings one by one.
left, right = [0, 0, 0, 1, 1, 1, 1], [2, 2, 2, 3, 3, 3, 3]
total = 0
for match in permutations(range(7)):
    E = {(left[i], right[match[i]]) for i in range(7)}
    total += sum(all(col[u] != col[v] for u, v in E) for col in product(range(3), repeat=4))
check(Fraction(total, 5040) == mean_number_of_3_colourings(1) == Fraction(96, 5),
      "N = 1: the mean of P(3) over all 5040 matchings is 96/5, as the formula says")
N = DATA["bipartite"]["N"]
mean = mean_number_of_3_colourings(N)
check(mean == Fraction(int(DATA["bipartite"]["numerator"]), int(DATA["bipartite"]["denominator"])),
      "N = %d: the mean of P(3) is the fraction in numbers.json" % N)
bound = 2 * Fraction(2187, 64) ** N
check(mean ** 2 < bound, "N = %d: (mean of P(3))^2 < 2 (2187/64)^N, and the quotient is %.4f" % (N, float(bound / mean ** 2)))
check(4 ** (4 * N) * Fraction(3, 4) ** (7 * N) == Fraction(2187, 64) ** N,
      "(2187/64)^N is the lower bound for P(4), so some graph with %d vertices has P(3)^2 < P(2)P(4)" % (4 * N))
check(len(str(mean.numerator)) == 1090 and mean // 10 ** 165 == 6703 and (7146 * 10 ** 165) ** 2 < bound < (7147 * 10 ** 165) ** 2
      and (mean * 1000) ** 2 < 938 ** 2 * bound, "size of these numbers; at most 938 of 1000 matchings do not give such a graph")

# ---------------------------------------------------------------------------------------------------------
# Part 3. k >= 5: the graphs S(a,b). Groups B1, B2, B3 of b vertices and A1, A2, A3 of a vertices. All edges between
# different B groups, and between Ai and Bj for i different from j. No other edges.
def exactly(n, top):            # number of ways to colour n vertices with exactly j given colours, all of them used
    return [sum((-1) ** (j - i) * comb(j, i) * i ** n for i in range(j + 1)) for j in range(top + 1)]

def P_sun(q, a, b):
    # B1, B2, B3 use exactly x, y, z colours, all different. Then a vertex of A1 can have any colour not used on B2, B3.
    use = exactly(b, q)
    total = 0
    for x in range(1, q):
        for y in range(1, q - x):
            for z in range(1, q - x - y + 1):
                total += (comb(q, x) * comb(q - x, y) * comb(q - x - y, z) * use[x] * use[y] * use[z]
                          * ((q - y - z) * (q - x - z) * (q - x - y)) ** a)
    return total

def sun_graph(a, b):
    V = [("B", i, s) for i in range(3) for s in range(b)] + [("A", i, s) for i in range(3) for s in range(a)]
    E = [(u, v) for n, u in enumerate(V) for v in V[:n] if u[1] != v[1] and "B" in (u[0], v[0])]
    return V, E

fine = True
for a in range(1, 4):
    for b in range(1, 4):
        V, E = sun_graph(a, b)
        g = groupings(V, E, 6)
        fine = fine and all(P_sun(q, a, b) == colourings(g, q) for q in range(2, 7)) and P_sun(2, a, b) == 0 < P_sun(3, a, b)
check(fine, "formula for S(a,b) against a direct count, a, b <= 3, q = 2..6; chromatic number 3")

for item in DATA["suns"]:
    k, a, b = item["k"], item["a"], item["b"]
    p = [P_sun(q, a, b) for q in (k - 1, k, k + 1)]
    check([str(x) for x in p] == item["P(k-1),P(k),P(k+1)"] and p[1] ** 2 < p[0] * p[2] and "%.4f" % (p[0] * p[2] / p[1] ** 2) == item["quotient"],
          "k = %d: S(%d,%d) with %d vertices has P(k)^2 < P(k-1)P(k+1), quotient %s" % (k, a, b, 3 * (a + b), item["quotient"]))
for k in range(5, 10):
    size = [item["a"] + item["b"] for item in DATA["suns"] if item["k"] == k][0]
    none = all(P_sun(k, a, s - a) ** 2 >= P_sun(k - 1, a, s - a) * P_sun(k + 1, a, s - a) for s in range(2, size) for a in range(1, s))
    check(none, "k = %d: no S(a,b) with fewer than %d vertices does it" % (k, 3 * size))

# The largest product of colour set sizes, g(q): u colours go to all three A groups, x_i colours to Bi and Ai.
def g(q, a, b):
    return max((x * y * z) ** b * ((u + x) * (u + y) * (u + z)) ** a
               for u in range(q - 2) for x in range(1, q - u - 1) for y in range(x, (q - u - x) // 2 + 1) for z in [q - u - x - y])

count = 0
for k in range(5, 25):
    for m in range(1, (k - 2) // 3 + 1):
        d = k - 1 - 3 * m
        s = m + d
        # smallest a, and then b, with ((s+1)/s)^(2a) < ((m+1)/m)^b < (s/(s-1))^(2a)
        a, b = next((a, b) for a in range(1, 200) for b in range(1, 4 * a + 1)
                    if Fraction(s + 1, s) ** (2 * a) < Fraction(m + 1, m) ** b < Fraction(s, s - 1) ** (2 * a))
        top, low, high = g(k, a, b), g(k - 1, a, b), g(k + 1, a, b)
        assert low >= m ** (3 * b) * s ** (3 * a) and high >= (m + 1) ** (3 * b) * s ** (3 * a)
        assert top ** 2 < low * high, (k, m)
        count += 1
check(True, "g(k)^2 < g(k-1)g(k+1) for all %d pairs (m,d) with k = 3m+d+1 <= 24" % count)
check(all(g(4 * m + 2, 1, 1) == 2 * m ** 2 * (m + 1) ** 2 * (2 * m + 1) ** 2 for m in range(1, 9)),
      "Seymour's sizes a = b: g(4m+2) = 2 m^2 (m+1)^2 (2m+1)^2 for m <= 8")
print("CONFIRMED")
