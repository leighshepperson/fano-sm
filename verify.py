#!/usr/bin/env python3
"""Exact cross-checks for paper/main.tex, rebuilt independently of the old suite.

Run: python verify.py
No network, cached certificates, numerical tolerances, or charge cutoffs.
"""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, ZZ, eye, linsolve, symbols, zeros
from sympy.matrices.normalforms import smith_normal_form


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def compose(a, b):
    return tuple(a[x - 1] for x in b)


ID = tuple(range(1, 8))


def inverse(a):
    return tuple(a.index(x) + 1 for x in ID)


def power(a, n):
    out = ID
    for _ in range(n):
        out = compose(out, a)
    return out


def order(a):
    return next(n for n in range(1, 169) if power(a, n) == ID)


def closure(gens):
    seen, todo = {ID}, deque([ID])
    while todo:
        g = todo.popleft()
        for s in gens:
            h = compose(g, s)
            if h not in seen:
                seen.add(h)
                todo.append(h)
    return seen


def linear_map(cols):
    def apply(x):
        y = 0
        for k in range(3):
            if x & (1 << k):
                y ^= cols[k]
        return y
    return tuple(apply(x) for x in ID)


def snf_factors(matrix):
    d = smith_normal_form(matrix, domain=ZZ)
    return [abs(int(d[i, i])) for i in range(min(d.shape)) if d[i, i]]


def orbit_list(items, action, group):
    remaining, result = set(items), []
    while remaining:
        first = min(remaining)
        orbit = {action(g, first) for g in group}
        check(orbit <= remaining, "orbits must partition the set")
        remaining -= orbit
        result.append(sorted(orbit))
    return result


def fano():
    group = sorted({linear_map((a, b, c)) for a in ID for b in ID
                    if a != b for c in ID if c not in (a, b, a ^ b)})
    a, b = linear_map((1, 3, 4)), linear_map((2, 4, 1))
    check(len(group) == 168 and closure([a, b]) == set(group), "GL3(2)")
    lines = sorted({tuple(sorted((x, y, x ^ y))) for x in ID for y in ID if x != y})
    edges = [(p - 1, 7 + i) for i, line in enumerate(lines) for p in line]
    edges.sort()
    check(len(lines) == 7 and len(edges) == 21, "Fano incidence counts")
    edge_index = {e: i for i, e in enumerate(edges)}
    boundary = zeros(14, 21)
    adjacency = [[] for _ in range(14)]
    for i, (u, v) in enumerate(edges):
        boundary[u, i], boundary[v, i] = -1, 1
        adjacency[u].append((v, i, 1))
        adjacency[v].append((u, i, -1))
    check(all(len(adj) == 3 for adj in adjacency), "cubic Heawood graph")

    visited, tree, todo = {0}, set(), deque([0])
    while todo:
        u = todo.popleft()
        for v, i, _ in adjacency[u]:
            if v not in visited:
                visited.add(v)
                tree.add(i)
                todo.append(v)
    check(len(visited) == 14 and len(tree) == 13, "connected graph")
    chords = sorted(set(range(21)) - tree)
    cycles = zeros(21, 8)
    for j, chord in enumerate(chords):
        u, v = edges[chord]
        cycles[chord, j] = 1
        todo, paths = deque([v]), {v: []}
        while todo and u not in paths:
            current = todo.popleft()
            for dest, i, sign in adjacency[current]:
                if i in tree and dest not in paths:
                    paths[dest] = paths[current] + [(i, sign)]
                    todo.append(dest)
        for i, sign in paths[u]:
            cycles[i, j] = sign
    check(boundary * cycles == zeros(14, 8), "cycles have zero boundary")
    check(cycles[chords, :] == eye(8), "fundamental cycles give integral coordinates")
    check(boundary.rank() == 13 and snf_factors(cycles) == [1] * 8,
          "rank and saturation of the cycle lattice")

    def vertex_map(g):
        return tuple([g[p - 1] - 1 for p in ID] +
                     [7 + lines.index(tuple(sorted(g[x - 1] for x in line))) for line in lines])

    def edge_map(g):
        perm = vertex_map(g)
        return tuple(edge_index[(perm[u], perm[v])] for u, v in edges)

    def act_edges(g, matrix):
        perm = edge_map(g)
        result = zeros(*matrix.shape)
        for src, dst in enumerate(perm):
            result[dst, :] = matrix[src, :]
        return result

    rho = {}
    for g in group:
        moved = act_edges(g, cycles)
        rho[g] = moved[chords, :]
        check(cycles * rho[g] == moved, "integral action reconstruction")
    for g in group:
        for s in (a, b):
            check(rho[compose(g, s)] == rho[g] * rho[s], "lattice action homomorphism")

    def h1(gens):
        # For a finite group and lattice M, H1 is the torsion subgroup of
        # coker(M -> M^r), m |-> ((g_i - 1)m)_i. This follows by taking
        # invariants in 0 -> M -> M_Q -> M_Q/M -> 0 and H1(G,M_Q)=0.
        stacked = Matrix.vstack(*(rho[g] - eye(8) for g in gens))
        return [d for d in snf_factors(stacked) if d > 1]

    check(h1([a, b]) == [3], "independent integral H1(GL3(2),St) = Z/3")
    singer = next(g for g in group if order(g) == 7)
    phi = next(g for g in group if order(g) == 3 and
               compose(compose(g, singer), inverse(g)) == power(singer, 2))
    subgroup, normaliser = closure([singer]), closure([singer, phi])
    check(len(subgroup) == 7 and len(normaliser) == 21, "Singer normaliser orders")
    actual_normaliser = {g for g in group if compose(compose(g, singer), inverse(g)) in subgroup}
    check(normaliser == actual_normaliser, "full normaliser independently enumerated")
    check(h1([singer]) == [] and h1([singer, phi]) == [3] and h1([phi]) == [3],
          "H1 of Singer subgroup, normaliser and C3")
    orbits = orbit_list(range(21), lambda g, i: edge_map(g)[i], subgroup)
    check([len(o) for o in orbits] == [7, 7, 7], "Singer flag orbits")
    orbit0 = orbits[0]
    orbit1 = sorted(edge_map(phi)[i] for i in orbit0)
    orbit2 = sorted(edge_map(phi)[i] for i in orbit1)
    check({tuple(o) for o in (orbit0, orbit1, orbit2)} == {tuple(o) for o in orbits},
          "Frobenius cycles the three flag orbits")
    c = [Matrix([int(i in o) for i in range(21)]) for o in (orbit0, orbit1, orbit2)]
    z = Matrix([-1] * 7 + [1] * 7)
    check(all(boundary * ci == z for ci in c), "orbit sums have primitive boundary")
    lattice = Matrix.hstack(c[1] - c[0], c[2] - c[1])
    A = Matrix([[0, -1], [1, -1]])
    check(act_edges(phi, lattice) == lattice * A, "augmentation lattice Frobenius matrix")
    check(snf_factors(lattice) == [1, 1] and (rho[singer] - eye(8)).rank() == 6,
          "the displayed lattice equals the full Singer-fixed lattice")
    check(eye(2) + A + A**2 == zeros(2) and snf_factors(A - eye(2)) == [1, 3],
          "Eisenstein norm and H1")
    check(len(orbit_list(range(21), lambda g, i: edge_map(g)[i], normaliser)) == 1,
          "normaliser is flag-transitive")

    # Dot-product polarity, including the required sign on oriented edges.
    polar_lines = {p: tuple(x for x in ID if (p & x).bit_count() % 2 == 0) for p in ID}
    dual_v = [7 + lines.index(polar_lines[p]) for p in ID]
    dual_v += [next(p - 1 for p in ID if polar_lines[p] == line) for line in lines]
    T0, T1 = zeros(14), zeros(21)
    for src, dst in enumerate(dual_v):
        T0[dst, src] = 1
    for i, (u, v) in enumerate(edges):
        T1[edge_index[(dual_v[v], dual_v[u])], i] = -1
    check(boundary * T1 == T0 * boundary and T0 * z == -z and T1**2 == eye(21),
          "oriented polarity and the negative cohomology generator")

    profile = Counter((order(g), int(rho[g].trace())) for g in group)
    check(profile == {(1, 8): 1, (2, 0): 21, (3, -1): 56, (4, 0): 42, (7, 1): 48},
          "Steinberg character from direct lattice action")
    print("Fano: 168 elements; rank 8 saturated lattice; H1(G)=Z/3; H1(S)=0; H1(N)=Z/3.")
    print("Singer augmentation matrix, integral orbit boundaries and oriented duality: PASS.")
    return group, a, b, rho


# Exact arithmetic in Z[alpha], alpha^2 + alpha + 2 = 0.
def qadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def qmul(x, y):
    a, b = x
    c, d = y
    return a * c - 2 * b * d, a * d + b * c - b * d


def qconj(x):
    return x[0] - x[1], -x[1]


def qsum(xs):
    result = (0, 0)
    for x in xs:
        result = qadd(result, x)
    return result


def mmul(a, b):
    return tuple(qsum(qmul(a[3*i+k], b[3*k+j]) for k in range(3))
                 for i in range(3) for j in range(3))


def determinant(a):
    positive = qsum(qmul(qmul(a[i], a[j]), a[k]) for i, j, k in ((0,4,8),(1,5,6),(2,3,7)))
    negative = qsum(qmul(qmul(a[i], a[j]), a[k]) for i, j, k in ((2,4,6),(1,3,8),(0,5,7)))
    return positive[0] - negative[0], positive[1] - negative[1]


def triplet(group, a, b, rho):
    # Source: ATLAS L27G1-Ar3aB0.g. Every group relation is independently
    # checked by propagating these matrices over all 168 Cayley vertices.
    one, zero, minus = (1, 0), (0, 0), (-1, 0)
    u_a = (one, (-1, -1), (0, 1), zero, minus, zero, zero, zero, minus)
    u_b = (zero, one, zero, zero, zero, one, one, zero, zero)
    u_id = (one, zero, zero, zero, one, zero, zero, zero, one)
    matrices, todo = {ID: u_id}, deque([ID])
    while todo:
        g = todo.popleft()
        for s, us in ((a, u_a), (b, u_b)):
            h, candidate = compose(g, s), mmul(matrices[g], us)
            if h in matrices:
                check(matrices[h] == candidate, "triplet respects every Cayley edge")
            else:
                matrices[h] = candidate
                todo.append(h)
    check(set(matrices) == set(group) and len(set(matrices.values())) == 168,
          "faithful triplet on the full finite group")
    norm, profile = 0, Counter()
    for g, matrix in matrices.items():
        chi = qsum(matrix[i] for i in (0, 4, 8))
        norm_chi = qmul(chi, qconj(chi))
        check(determinant(matrix) == (1, 0), "triplet determinant one")
        check(norm_chi == (int(rho[g].trace()) + 1, 0), "End0(U) = St character")
        norm += norm_chi[0]
        profile[(order(g), chi)] += 1
    check(norm == 168, "triplet irreducibility by character norm")
    check(profile[(7, (0, 1))] == 24 and profile[(7, (-1, -1))] == 24,
          "conjugate order-seven characters")
    print("Triplet: faithful exact 3x3 matrices on all 168 elements; det=1; End0(U)=St: PASS.")


def hamilton(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def doublet():
    units = {tuple(F(sign if j == i else 0) for j in range(4))
             for i in range(4) for sign in (-1, 1)}
    tetra = units | {tuple(F(s, 2) for s in signs) for signs in product((-1, 1), repeat=4)}
    check(len(tetra) == 24, "24 Hurwitz units")
    check(all(sum(x*x for x in q) == 1 for q in tetra), "quaternion norm one")
    check(all(hamilton(x, y) in tetra for x in tetra for y in tetra), "binary tetrahedral closure")
    # Trace of the natural complex doublet is twice the real part.
    fs = sum(2 * hamilton(q, q)[0] for q in tetra) / 24
    norm = sum((2 * q[0])**2 for q in tetra) / 24
    check(fs == -1 and norm == 1, "quaternionic irreducible doublet")
    check(3 * 1**2 + 3**2 + 3 * 2**2 == 24, "irreducible degree exhaustion")
    check({2*k % 3 for k in range(3)} == {0, 1, 2}, "unique determinant-trivial twist")
    print("Binary tetrahedral doublet: exact group closure, character norm=1, FS=-1: PASS.")


def dim3(a, b):
    return (a+1)*(b+1)*(a+b+2)//2


def cubic3(a, b):
    return F(dim3(a, b)*(a-b)*(a+2*b+3)*(2*a+b+3), 60)


def index3(a, b):
    return F(dim3(a, b)*(a*a+b*b+a*b+3*a+3*b), 12)


def anomaly(label):
    a, b, d, y = label
    r = dim3(a, b)
    s = d*(d*d-1)//6
    return Matrix([d*cubic3(a,b), d*index3(a,b)*y, r*s*y, r*d*y**3, r*d*y])


def dual(label):
    a, b, d, y = label
    return b, a, d, -y


def completion():
    irreps = [(a, b, dim3(a, b), cubic3(a, b))
              for a in range(10) for b in range(10) if dim3(a, b) <= 10]
    # Labels >=10 already have dimension >=66 by monotonicity of dim3.
    check(sorted((r, int(A)) for a,b,r,A in irreps) ==
          sorted([(1,0),(3,1),(3,-1),(6,7),(6,-7),(8,0),(10,27),(10,-27)]),
          "complete SU3 dimension-ten band")
    coloured = [(a,b,d) for a,b,r,_ in irreps if r > 1 for d in range(1, 10//r+1)]
    surviving = []

    def visit(start, remaining, labels, anomaly3):
        if anomaly3 == -1:
            surviving.append(tuple(labels))
        for i in range(start, len(coloured)):
            a,b,d = coloured[i]
            size = dim3(a,b)*d
            if size <= remaining:
                visit(i, remaining-size, labels+[coloured[i]], anomaly3+d*cubic3(a,b))

    visit(0, 10, [], F(0))
    expected = {
        ((0,1,1),),
        tuple(sorted([(0,1,1),(0,1,1),(1,0,1)])),
        tuple(sorted([(0,1,2),(1,0,1)])),
    }
    check({tuple(sorted(s)) for s in surviving} == expected,
          "all coloured shapes with budget ten and cubic anomaly -1")
    q,u,e = symbols("q u e")
    check(linsolve([-3+3*q, 2+2*q+u, 6*q+3*u+e], (q,u,e)) == {(1,-4,6)},
          "linear equations uniquely fix all charges")
    W = [(1,0,1,2),(0,0,2,-3)]
    X = [(0,1,2,1),(1,0,1,-4),(0,0,1,6)]
    check(sum((anomaly(r) for r in W), zeros(5,1)) == Matrix([1,2,-3,-30,0]),
          "anchor anomaly vector")
    check(sum((anomaly(r) for r in W+X), zeros(5,1)) == zeros(5,1), "all five anomalies vanish")
    check(all((y-2*(a-b)+3*(d-1)) % 6 == 0 for a,b,d,y in W+X), "global-form descent")
    check(all(dual(r) not in W+X for r in W+X), "total chirality")
    check(sum(dim3(a,b)*d for a,b,d,y in X) == 10, "completion dimension")
    check(sum(dim3(a,b)*int(d%4==2) for a,b,d,y in W+X)%2 == 0, "Witten parity")
    # Exterior powers: det U, wedge^2 U tensor H, U tensor det H.
    check(set(X) == {(0,0,1,3*2),(0,1,2,2*2-3),(1,0,1,2+2*(-3))}, "exterior cube")
    mirror = W + [dual(r) for r in W]
    check(sum((anomaly(r) for r in mirror), zeros(5,1)) == zeros(5,1), "chirality negative control")
    print("Completion: exhaustive coloured shapes; unbounded symbolic charges (1,-4,6); all anomalies: PASS.")


def main():
    group, a, b, rho = fano()
    triplet(group, a, b, rho)
    doublet()
    completion()
    print("All exact cross-checks passed. General proofs and imported theorems are in paper/main.tex.")


if __name__ == "__main__":
    main()
