"""
the PG(6,2) suite adversarial twin shared library. Fresh code, exact integer arithmetic only.

Contents:
  - F_{2^n} arithmetic on int bitmasks, primitivity verification
  - exact Smith Normal Form with unimodular transforms (own implementation,
    self-verifying: checks U*A*V == D and det(U),det(V) in {+1,-1} each call)
  - saturated integer kernels, integer solving, quotient-group invariants
"""

from fractions import Fraction
import sympy
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


# ---------------------------------------------------------------- field F_2^n

class F2n:
    """F_{2^n} = F_2[x]/(poly). Elements are ints; bit i = coeff of x^i.
    poly is an int including the x^n bit."""

    def __init__(self, n, poly):
        self.n = n
        self.poly = poly
        self.q = 1 << n
        assert poly >> n == 1, "poly must be monic of degree n"

    def mul(self, a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            b >>= 1
            a <<= 1
            if a & self.q:
                a ^= self.poly
        return r

    def sq(self, a):
        return self.mul(a, a)

    def pow(self, a, e):
        r = 1
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def inv(self, a):
        assert a != 0
        return self.pow(a, self.q - 2)

    def order_of_x(self):
        """multiplicative order of the class of x (the element 2)."""
        e, k = 2, 1
        while e != 1:
            e = self.mul(e, 2)
            k += 1
        return k

    def is_primitive(self):
        return self.order_of_x() == self.q - 1

    def mult_matrix(self, a):
        """n x n matrix over F_2 (list of int rows? -> we return column action
        as list of images of basis vectors x^j, each an int bitmask)."""
        return [self.mul(a, 1 << j) for j in range(self.n)]

    def frob_matrix(self):
        """images of basis vectors under v -> v^2"""
        return [self.sq(1 << j) for j in range(self.n)]


def poly_is_irreducible_mod2(coeff_int, n):
    """cross-check with sympy: factor the polynomial over GF(2)."""
    x = sympy.symbols('x')
    p = sum(((coeff_int >> i) & 1) * x**i for i in range(n + 1))
    fac = sympy.factor_list(sympy.Poly(p, x, modulus=2))
    return len(fac[1]) == 1 and fac[1][0][1] == 1


# ------------------------------------------------------- exact SNF w/ transforms

def _det_pm1(M):
    """exact determinant of an integer matrix, must be +-1."""
    d = Matrix(M).det()
    return int(d)


def snf_transforms(A_rows):
    """A_rows: list of lists (m x n integers).
    Returns (D, U, V, invariants) with U*A*V = D, U (m x m), V (n x n)
    unimodular, D diagonal with d_1 | d_2 | ... (nonneg). Pure python ints.
    Self-verifies the transform identity exactly."""
    m = len(A_rows)
    n = len(A_rows[0]) if m else 0
    A = [list(map(int, row)) for row in A_rows]
    U = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def row_op(i, j, c):  # row_i += c*row_j  (on A and U)
        A[i] = [a + c * b for a, b in zip(A[i], A[j])]
        U[i] = [a + c * b for a, b in zip(U[i], U[j])]

    def col_op(i, j, c):  # col_i += c*col_j
        for r in range(m):
            A[r][i] += c * A[r][j]
        for r in range(n):
            V[r][i] += c * V[r][j]

    def row_swap(i, j):
        A[i], A[j] = A[j], A[i]
        U[i], U[j] = U[j], U[i]

    def col_swap(i, j):
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    def row_neg(i):
        A[i] = [-a for a in A[i]]
        U[i] = [-a for a in U[i]]

    t = 0
    while t < min(m, n):
        # find pivot: nonzero entry of minimal abs value in A[t:, t:]
        piv = None
        best = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < best):
                    best = abs(A[i][j])
                    piv = (i, j)
        if piv is None:
            break
        pi, pj = piv
        row_swap(t, pi)
        col_swap(t, pj)
        if A[t][t] < 0:
            row_neg(t)
        # clear row and column t
        done = False
        while not done:
            done = True
            for i in range(t + 1, m):
                if A[i][t] != 0:
                    q = A[i][t] // A[t][t]
                    row_op(i, t, -q)
                    if A[i][t] != 0:  # remainder nonzero: swap up, repeat
                        row_swap(t, i)
                        if A[t][t] < 0:
                            row_neg(t)
                        done = False
            for j in range(t + 1, n):
                if A[t][j] != 0:
                    q = A[t][j] // A[t][t]
                    col_op(j, t, -q)
                    if A[t][j] != 0:
                        col_swap(t, j)
                        done = False
            if done:
                # divisibility: A[t][t] must divide all entries below-right
                for i in range(t + 1, m):
                    for j in range(t + 1, n):
                        if A[i][j] % A[t][t] != 0:
                            row_op(t, i, 1)
                            done = False
                            break
                    if not done:
                        break
        t += 1

    invariants = [A[i][i] for i in range(min(m, n)) if A[i][i] != 0]
    # exact self-verification
    assert abs(_det_pm1(U)) == 1, "U not unimodular"
    assert abs(_det_pm1(V)) == 1, "V not unimodular"
    UM = Matrix(U) * Matrix(A_rows) * Matrix(V)
    D = Matrix(A)
    assert UM == D, "U*A*V != D"
    for i in range(min(m, n)):
        for j in range(min(m, n)):
            if i != j:
                assert A[i][j] == 0
    for k in range(len(invariants) - 1):
        assert invariants[k + 1] % invariants[k] == 0, "divisibility fails"
    return A, U, V, invariants


def kernel_basis(A_rows):
    """Saturated basis of {x in Z^n : A x = 0} as list of column vectors.
    Uses SNF: columns of V beyond the rank. Automatically a direct summand."""
    m = len(A_rows)
    n = len(A_rows[0])
    D, U, V, inv = snf_transforms(A_rows)
    r = len(inv)
    cols = []
    for j in range(r, n):
        cols.append([V[i][j] for i in range(n)])
    # verify
    MA = Matrix(A_rows)
    for c in cols:
        assert MA * Matrix(n, 1, c) == Matrix.zeros(m, 1)
    return cols


class IntSolver:
    """Solve A x = b in integers for a FIXED matrix A, reusing one SNF."""

    def __init__(self, A_rows):
        self.A = [list(map(int, r)) for r in A_rows]
        self.m = len(A_rows)
        self.n = len(A_rows[0]) if self.m else 0
        self.D, self.U, self.V, self.inv = snf_transforms(A_rows)

    def solve(self, b):
        m, n = self.m, self.n
        Ub = [sum(self.U[i][j] * b[j] for j in range(m)) for i in range(m)]
        x = [0] * n
        r = len(self.inv)
        for i in range(m):
            di = self.D[i][i] if i < min(m, n) else 0
            if i < r:
                if Ub[i] % di != 0:
                    return None
                x[i] = Ub[i] // di
            else:
                if Ub[i] != 0:
                    return None
        xv = [sum(self.V[i][j] * x[j] for j in range(n)) for i in range(n)]
        # exact verification
        for i in range(m):
            assert sum(self.A[i][j] * xv[j] for j in range(n)) == b[i]
        return xv


def solve_int(A_rows, b):
    """One integer solution x of A x = b, or None. Exact."""
    return IntSolver(A_rows).solve(b)


def quotient_invariants(sub_cols, amb_cols):
    """Invariant factors of  span(amb_cols) / span(sub_cols)  where the
    sub lattice is contained in the ambient lattice (both given by integer
    column lists in a common Z^n).  Returns (invariant_factors, free_rank)."""
    n = len(amb_cols[0])
    k = len(amb_cols)
    Amb = [[amb_cols[j][i] for j in range(k)] for i in range(n)]  # n x k
    solver = IntSolver(Amb)
    coords = []
    for c in sub_cols:
        y = solver.solve(c)
        assert y is not None, "sub lattice not inside ambient lattice"
        coords.append(y)
    if not coords:
        return [], k
    C = [[coords[j][i] for j in range(len(coords))] for i in range(k)]  # k x m
    D, U, V, inv = snf_transforms(C)
    free_rank = k - len(inv)
    return [i for i in inv if i != 1], free_rank


def snf_invariants_crosscheck(A_rows):
    """cross-check invariant factors against sympy's smith_normal_form."""
    M = smith_normal_form(Matrix(A_rows), domain=ZZ)
    inv = []
    for i in range(min(M.shape)):
        v = int(M[i, i])
        if v != 0:
            inv.append(abs(v))
    inv.sort()
    return inv
