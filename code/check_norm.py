"""Exact checks for the note on regular simplices in the cube.

For a Hadamard matrix H of order N whose first column is all ones, the rows with the first entry removed are
the vertices of a regular simplex S in [-1,1]^n, n = N-1. The script computes, in exact rational arithmetic,
  (a) the norm of the interpolation projector, max over cube vertices x of sum_j |lambda_j(x)|, from the
      barycentric coordinates obtained by solving the linear system (no use of the Hadamard structure), and
  (b) the switching-class excess sigma(H) = max over s, t in {+1,-1}^N of s^T H t,
and checks that N * (a) = (b). It also checks the block construction of a regular matrix of order q^2.
"""
import itertools
from fractions import Fraction


def sylvester(m):
    H = [[1]]
    for _ in range(m):
        H = [r + r for r in H] + [r + [-x for x in r] for r in H]
    return H


def paley12():
    q = 11
    sq = {(i * i) % q for i in range(1, q)}
    chi = lambda a: 0 if a % q == 0 else (1 if a % q in sq else -1)
    Q = [[chi(j - i) for j in range(q)] for i in range(q)]
    # Paley I: H = I + S with S = [[0, 1^T], [-1, Q]]
    S = [[0] + [1] * q] + [[-1] + Q[i] for i in range(q)]
    return [[S[i][j] + (1 if i == j else 0) for j in range(q + 1)] for i in range(q + 1)]


def is_hadamard(H):
    N = len(H)
    return all(sum(H[i][k] * H[j][k] for k in range(N)) == (N if i == j else 0) for i in range(N) for j in range(N))


def normalize_first_column(H):
    return [[x * r[0] for x in r] for r in H]


def solve(A, b):
    n = len(A)
    M = [[Fraction(v) for v in A[i]] + [Fraction(b[i])] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [M[r][k] - f * M[c][k] for k in range(n + 1)]
    return [M[i][n] / M[i][i] for i in range(n)]


def projector_norm(H):
    """max over x in {-1,1}^n of sum_j |lambda_j(x)|, lambda from sum_j lambda_j (1, v_j) = (1, x)."""
    N = len(H)
    AT = [[H[j][i] for j in range(N)] for i in range(N)]  # columns are the augmented vertices (1, v_j)
    best = Fraction(0)
    for x in itertools.product((1, -1), repeat=N - 1):
        lam = solve(AT, (1,) + x)
        best = max(best, sum(abs(v) for v in lam))
    return best


def switching_excess(H):
    N = len(H)
    best = 0
    for t in itertools.product((1, -1), repeat=N):
        best = max(best, sum(abs(sum(H[i][k] * t[k] for k in range(N))) for i in range(N)))
    return best


def block_regular(Hq):
    """Order q^2 regular matrix with block (i,j) = h_{j-i}^T h_{j-i}, rows h_i of Hq with h_0 = all ones."""
    q = len(Hq)
    G = [[x * c for x, c in zip(r, Hq[0])] for r in Hq]  # column signs so that row 0 is all ones
    C = [[[G[i][a] * G[i][b] for b in range(q)] for a in range(q)] for i in range(q)]
    return [[C[(J - I) % q][a][b] for J in range(q) for b in range(q)] for I in range(q) for a in range(q)]


if __name__ == "__main__":
    cases = [("order 2", sylvester(1)), ("order 4", sylvester(2)), ("order 8", sylvester(3)),
             ("order 12 (Paley)", paley12()), ("order 16 (Sylvester)", sylvester(4))]
    for name, H in cases:
        assert is_hadamard(H), name
        H = normalize_first_column(H)
        N = len(H)
        sig = switching_excess(H)
        nm = projector_norm(H) if N <= 12 else None
        line = f"{name}: N={N} sigma={sig} sigma/N={Fraction(sig, N)} sqrt(N)^2={N}"
        if nm is not None:
            assert N * nm == sig, (name, nm, sig)
            line += f" norm={nm} (N*norm == sigma)"
        print(line)
    for q, H in ((2, sylvester(1)), (4, sylvester(2))):
        R = block_regular(H)
        N = q * q
        assert is_hadamard(R)
        assert all(sum(r) == q for r in R) and all(sum(R[i][j] for i in range(N)) == q for j in range(N))
        print(f"block construction from order {q}: order {N} regular, row and column sums {q}, excess {sum(map(sum, R))} = N^(3/2)")
