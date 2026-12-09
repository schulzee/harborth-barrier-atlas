#!/usr/bin/env python3
"""
Standalone Pure-Python Stdlib Exact Verifier — Category IX Structural Barriers
(Barriers IX.1, IX.2, IX.3, IX.5, IX.6; Barrier IX.4 is verified in the companion
standalone pure-stdlib verifier verify_direction6_geodesic_gmatrix_barrier.py).

100% pure-Python standard library (Python 3.9+ portable), ZERO NumPy/SciPy/NetworkX,
ZERO float literals, ZERO '/' operators, ZERO '//' operators, ZERO assert statements,
ZERO external file reads, ZERO /tmp writes.

Sections:
  Section 1 (Barrier IX.1): Real-Field P^2*Delta SDP Mirror-Reflection Collapse
                            Theorem (under mirror-compatible space/weights/evaluation,
                            q_{Dbar} == -q_D => universal q_D >= 0 collapses to q_D == 0)
                            & 100% Exact-Q Evaluation-Image Sylvester Inertia Barrier
                            across V_grid (36-dim, rk 28), P_{(1,1,1,1)} (16-dim, rk 15),
                            S_{sym-phant} (10-dim, rk 9), Conjecture-D S(3,3,3)/(3,3,4),
                            and 3-axis 9-block spaces (dim 9 rk 9; dim 25 rk 21), with
                            full bilinear basis cycle-validity checks.
  Section 2 (Barrier IX.2): Decisive Falsification of Raw Three-Axis Joint Rotation
                            Compatibility (JRC) R_A + R_B + R_C - X >= H across all
                            3 drawing classes (2-page K_{2,2,3} gap=-5, straight-line
                            K_{3,3,3} gap=-6, spherical geodesic K_{3,3,3} gap=-3),
                            with Woodall D_s verified against exact BFS (s=4,5,6).
  Section 3 (Barrier IX.3): l=3 Fixed-Embedding Gap/Dual Phantom-Routing Obstruction
                            on exact-integer optimal Harborth K_{3,3,3} (27 > 21) and
                            K_{3,3,4} (35 > 29) (100% exact-Q planarization dual, zero
                            atan2/floats), l=2 model-feasibility contrast, & exact
                            parity-wise bivariate polynomial shortfalls for relaxed
                            0-offdiag single-grid K_{1^l,m,n} (l=1..3: (1/4)mn+O(m+n);
                            l=4: linear, +4m for even m=n, +3m for odd m=n) + K_{2k}-M / K_{2k}-e Harborth identities.
  Section 4 (Barrier IX.5): Char-2 Defective-Radical Quadratic Embedding Theorem (+0 gain)
                            over GF(2^16) on Path A S + V_Hankel (K_{3,3,3}, K_{3,3,4},
                            K_{3,4,4}: q_D|_R != 0 breaks quotient Arf, complements realize
                            both Arf=0 and Arf=1, explicit isometric embedding into H^{2(r+d_R)}),
                            direct GF(2^16) verification of q_D|_{B_9^{mix}} == 0 on Harborth
                            Oct(6) & 3-ray K_{3,3,3}, PLUS 3-Fold Deleted-Product tau_D == 0
                            on ALL disjoint 3-triangle triples of Harborth Oct(6) (K_{3,3,3}:
                            0/36, K_{3,3,4}: 0/144, K_{4,4,4}: 0/2304), S^2 p_inf-invariance
                            checks, and exact-Q R-III jump rank 36/36 (0/36 fixed R-III-
                            invariant linear functionals of the 36 rainbow tau_D coordinates).
  Section 5 (Barrier IX.6): Explicit Straight-Line R^2 Antipodal-Free Harborth-Attaining
                            Felsner-Type Obstructions WITNESS_K333_CPF_R2 (9v, 27e, cr=15)
                            and WITNESS_K334_CPF_R2 (10v, 33e, cr=25) (0 collinear,
                            0 triple crossings, clean=[0,0,0], shellable=False), plus
                            positive contrast dynamic antipodal shellability of Harborth_6ray.

Safe under:
    OMP_NUM_THREADS=1 python3 -B -O -W error verify_harborth_barriers_cat9.py
"""

import collections
import heapq
import itertools
import math
import time
from fractions import Fraction


def _fail(msg):
    raise RuntimeError("VERIFICATION FAILURE: " + msg)


def _check(cond, msg):
    if not cond:
        _fail(msg)


def _floor_div(a, b):
    q, _ = divmod(a, b)
    return q


def _div_exact(a, b):
    q, r = divmod(a, b)
    if r != 0:
        _fail("inexact integer division %d / %d" % (a, b))
    return q


def _fdiv(a, b):
    if b == 0:
        _fail("rational division by zero")
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def _popcount(x):
    return bin(x).count("1")


def z_fn(k):
    return _floor_div(k, 2) * _floor_div(k - 1, 2)


def Z_bip(a, b):
    return z_fn(a) * z_fn(b)


def Z_kn(n):
    return _div_exact(
        _floor_div(n, 2) * _floor_div(n - 1, 2) * _floor_div(n - 2, 2) * _floor_div(n - 3, 2),
        4,
    )


def H_tri(l, m, n):
    return (
        Z_bip(l, m + n)
        + Z_bip(m, l + n)
        + Z_bip(n, l + m)
        - Z_bip(l, m)
        - Z_bip(l, n)
        - Z_bip(m, n)
    )


def H_multi(xs):
    r = len(xs)
    s = sum(xs)
    c = sum(1 for x in xs if (x & 1) == 1)
    sum4 = sum(a * b * d * e for a, b, d, e in itertools.combinations(xs, 4))
    c2 = _floor_div(c, 2)
    t_c = 3 * _div_exact(c2 * (c2 - 1), 2)
    sum_ee = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if (xs[i] & 1) == 0 and (xs[j] & 1) == 0)
    sum_eo = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if ((xs[i] + xs[j]) & 1) == 1)
    sum_oo = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if (xs[i] & 1) == 1 and (xs[j] & 1) == 1)
    bracket = 3 * sum4 + t_c - c2 * sum_ee - _floor_div(c - 1, 2) * sum_eo - _floor_div(c - 2, 2) * sum_oo
    pair_term = sum(z_fn(x) * z_fn(s - x) for x in xs) - sum(
        z_fn(xs[i]) * z_fn(xs[j]) for i in range(r) for j in range(i + 1, r)
    )
    return _div_exact(bracket, 8) + pair_term


# ---------------------------------------------------------------------------
# Exact 2D & 3D integer geometry helpers
# ---------------------------------------------------------------------------
def orient2(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def cross3(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def det3(a, b, c):
    return dot3(cross3(a, b), c)


def alg_cross_S2(a, b, c, d):
    n1 = cross3(a, b)
    n2 = cross3(c, d)
    if n1 == (0, 0, 0) or n2 == (0, 0, 0):
        _fail("Antipodal endpoints on S^2")
    w = cross3(n1, n2)
    if w == (0, 0, 0):
        _fail("Coplanar arcs on S^2")
    sa = dot3(cross3(w, b), n1)
    sb = dot3(cross3(a, w), n1)
    sc = dot3(cross3(w, d), n2)
    sd = dot3(cross3(c, w), n2)
    if sa == 0 or sb == 0 or sc == 0 or sd == 0:
        _fail("Vertex lies on non-incident arc on S^2")
    if sa > 0 and sb > 0 and sc > 0 and sd > 0:
        return 1
    if sa < 0 and sb < 0 and sc < 0 and sd < 0:
        return -1
    return 0


def signed_cross_S2_pt(a, b, c, d):
    n1 = cross3(a, b)
    n2 = cross3(c, d)
    w = cross3(n1, n2)
    sa = dot3(cross3(w, b), n1)
    sb = dot3(cross3(a, w), n1)
    sc = dot3(cross3(w, d), n2)
    sd = dot3(cross3(c, w), n2)
    if sa > 0 and sb > 0 and sc > 0 and sd > 0:
        return 1, w
    if sa < 0 and sb < 0 and sc < 0 and sd < 0:
        return -1, (-w[0], -w[1], -w[2])
    return 0, None


def cyclic_order_2D_exact(v, nbr_pts):
    vx, vy = v
    upper = []
    lower = []
    for key, (px, py) in nbr_pts.items():
        dx, dy = px - vx, py - vy
        if dy > 0 or (dy == 0 and dx > 0):
            upper.append((key, dx, dy))
        else:
            lower.append((key, dx, dy))

    def sort_half(arr):
        res = []
        for item in arr:
            pos = len(res)
            for idx, cur in enumerate(res):
                cr = cur[1] * item[2] - cur[2] * item[1]
                if cr == 0:
                    _fail("Collinear rays 2D")
                if cr < 0:
                    pos = idx
                    break
            res.insert(pos, item)
        return [x[0] for x in res]

    return sort_half(upper) + sort_half(lower)


def cyclic_order_S2_exact(v, nbr_pts):
    keys = list(nbr_pts.keys())
    u0 = nbr_pts[keys[0]]
    upper = []
    lower = []
    for k in keys[1:]:
        d = det3(v, u0, nbr_pts[k])
        if d == 0:
            _fail("Collinear rays S^2")
        if d > 0:
            upper.append(k)
        else:
            lower.append(k)

    def sort_half(arr):
        res = []
        for k in arr:
            uk = nbr_pts[k]
            pos = len(res)
            for idx, ck in enumerate(res):
                d = det3(v, nbr_pts[ck], uk)
                if d == 0:
                    _fail("Collinear rays half S^2")
                if d < 0:
                    pos = idx
                    break
            res.insert(pos, k)
        return res

    return [keys[0]] + sort_half(upper) + sort_half(lower)


def make_oct6_S2(l, m, N, split_A=None, A_tang=(0, -7, 11)):
    S = 1000000000
    S_CL = 100000
    a_pos, a_neg = (_floor_div(l, 2), l - _floor_div(l, 2)) if split_A is None else split_A
    b_pos, b_neg = _floor_div(m + 1, 2), _floor_div(m, 2)
    c_pos, c_neg = _floor_div(N, 2), _floor_div(N + 1, 2)

    def build_pair(bp, bn, np_, nn_, tang, seed):
        pts = []
        mp = (seed * 13 + 7, seed * 17 + 11, seed * 19 + 23)
        mn = (-seed * 29 - 5, -seed * 31 - 13, -seed * 37 - 17)
        for k in range(np_):
            d = k + 1
            bend = (d * d * 3 + seed, d * d * 5 + 2, d * d * 7 + 3)
            pts.append(tuple(S * bp[r] + 1000 * mp[r] + S_CL * d * tang[r] + bend[r] for r in range(3)))
        for k in range(nn_):
            d = k + 1
            bend = (d * d * 11 + seed + 1, d * d * 13 + 5, d * d * 17 + 7)
            pts.append(tuple(S * bn[r] + 1000 * mn[r] - S_CL * d * tang[r] + bend[r] for r in range(3)))
        return pts

    A = build_pair((1, 0, 0), (-1, 0, 0), a_pos, a_neg, A_tang, 1)
    B = build_pair((0, 1, 0), (0, -1, 0), b_pos, b_neg, (7, 0, 11), 2)
    C = build_pair((0, 0, 1), (0, 0, -1), c_pos, c_neg, (-7, 11, 0), 3)
    return A, B, C


def make_int_harborth_rect(l, m, n):
    """Exact-integer 2D Harborth 6-ray straight-line drawing achieving cr == H(l, m, n)."""
    S = 10000000
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83)

    def axis_int(sz, idx):
        a = _floor_div(sz + 1, 2)
        if idx < a:
            return _floor_div(S * (idx + 1), a + 1)
        return -S * (3 + (idx - a))

    pts = []
    idx = 0
    for i in range(l):
        t = axis_int(l, i)
        pts.append((t, primes[idx] * (i + 1) * (i + 2)))
        idx += 1
    for j in range(m):
        t = axis_int(m, j)
        pts.append((primes[idx] * (j + 2) * (j + 5), t))
        idx += 1
    for k in range(n):
        t = axis_int(n, k)
        eps = primes[idx] * (k + 3) * (k + 7)
        pts.append((-t + eps, -t - eps))
        idx += 1
    return pts


def check_general_position_2d(pts, edges):
    V = len(pts)
    if len(set(pts)) != V:
        _fail("Duplicate 2D vertices")
    for i, j, k in itertools.combinations(range(V), 3):
        if orient2(pts[i], pts[j], pts[k]) == 0:
            _fail("Collinear triple in 2D: (%d,%d,%d)" % (i, j, k))
    cross_pts = set()
    cross_pairs = []
    for ei in range(len(edges)):
        u1, v1 = edges[ei]
        p1, p2 = pts[u1], pts[v1]
        for ej in range(ei + 1, len(edges)):
            u2, v2 = edges[ej]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            p3, p4 = pts[u2], pts[v2]
            o1 = orient2(p1, p2, p3)
            o2 = orient2(p1, p2, p4)
            o3 = orient2(p3, p4, p1)
            o4 = orient2(p3, p4, p2)
            if (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0):
                dx1, dy1 = p2[0] - p1[0], p2[1] - p1[1]
                dx2, dy2 = p4[0] - p3[0], p4[1] - p3[1]
                den = dx1 * dy2 - dy1 * dx2
                t_num = (p3[0] - p1[0]) * dy2 - (p3[1] - p1[1]) * dx2
                ix = Fraction(p1[0] * den + t_num * dx1, den)
                iy = Fraction(p1[1] * den + t_num * dy1, den)
                if (ix, iy) in cross_pts:
                    _fail("Triple crossing in 2D at (%s, %s)" % (ix, iy))
                cross_pts.add((ix, iy))
                cross_pairs.append((ei, ej))
    return cross_pairs


# ===========================================================================
# SECTION 1: BARRIER IX.1 — REAL-FIELD P^2*Delta SDP MIRROR COLLAPSE & EXACT-Q INERTIA
# ===========================================================================
def _lagrange_weights_Q(nodes):
    n = len(nodes)
    w = []
    for i in range(n):
        p = Fraction(1)
        for j in range(n):
            if i != j:
                p *= nodes[i] - nodes[j]
        w.append(_fdiv(Fraction(1), p))
    return w


def _nullspace_Q(rows, ncols):
    M = [[Fraction(x) for x in r] for r in rows]
    R = len(M)
    piv_cols = []
    rk = 0
    for c in range(ncols):
        piv = -1
        for r in range(rk, R):
            if M[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != rk:
            M[rk], M[piv] = M[piv], M[rk]
        inv = _fdiv(Fraction(1), M[rk][c])
        row_rk = M[rk]
        for j in range(c, ncols):
            row_rk[j] *= inv
        for r in range(R):
            if r != rk and M[r][c] != 0:
                f = M[r][c]
                row_r = M[r]
                for j in range(c, ncols):
                    row_r[j] -= f * row_rk[j]
        piv_cols.append((rk, c))
        rk += 1
    piv_set = {c for _, c in piv_cols}
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = [Fraction(0)] * ncols
        v[fc] = Fraction(1)
        for pr, pc in piv_cols:
            v[pc] = -M[pr][fc]
        basis.append(v)
    return basis


def _row_basis_Q(mat_Q):
    """Exact row basis over Q via exact Fraction Gaussian elimination on M^T."""
    R = len(mat_Q)
    if R == 0:
        return []
    C = len(mat_Q[0])
    MOD = 1000000007

    def to_mod(x):
        return (x.numerator * pow(x.denominator, MOD - 2, MOD)) % MOD

    # Fast mod-p pivot selection, then exact-Q verification of full row rank AND span!
    MT = [[to_mod(mat_Q[r][c]) for r in range(R)] for c in range(C)]
    basis_idx = []
    rk = 0
    for r_orig in range(R):
        piv = -1
        for c in range(rk, C):
            if MT[c][r_orig] != 0:
                piv = c
                break
        if piv == -1:
            continue
        if piv != rk:
            MT[rk], MT[piv] = MT[piv], MT[rk]
        inv = pow(MT[rk][r_orig], MOD - 2, MOD)
        row_rk = MT[rk]
        for j in range(r_orig, R):
            row_rk[j] = (row_rk[j] * inv) % MOD
        for c in range(rk + 1, C):
            f = MT[c][r_orig]
            if f:
                row_c = MT[c]
                for j in range(r_orig, R):
                    row_c[j] = (row_c[j] - f * row_rk[j]) % MOD
        basis_idx.append(r_orig)
        rk += 1
    # Verify exact-Q rank on the full matrix equals len(basis_idx) via Fraction RREF!
    M = [[Fraction(x) for x in row] for row in mat_Q]
    rk_q = 0
    for c in range(C):
        piv = -1
        for r in range(rk_q, R):
            if M[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != rk_q:
            M[rk_q], M[piv] = M[piv], M[rk_q]
        inv = _fdiv(Fraction(1), M[rk_q][c])
        row_rk = M[rk_q]
        for j in range(c, C):
            row_rk[j] *= inv
        for r in range(rk_q + 1, R):
            if M[r][c] != 0:
                f = M[r][c]
                row_r = M[r]
                for j in range(c, C):
                    row_r[j] -= f * row_rk[j]
        rk_q += 1
    _check(rk_q == len(basis_idx), "Exact-Q row rank mismatch %d != %d" % (rk_q, len(basis_idx)))
    return basis_idx


def _sylvester_inertia_Q(A):
    """100% exact rational Sylvester inertia (n_pos, n_zero, n_neg) of symmetric Fraction matrix A."""
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] for i in range(n)]
    n_pos = 0
    n_neg = 0
    i = 0
    while i < n:
        piv_d = -1
        for k in range(i, n):
            if M[k][k] != 0:
                piv_d = k
                break
        if piv_d != -1:
            if piv_d != i:
                M[i], M[piv_d] = M[piv_d], M[i]
                for r in range(n):
                    M[r][i], M[r][piv_d] = M[r][piv_d], M[r][i]
            d = M[i][i]
            if d > 0:
                n_pos += 1
            else:
                n_neg += 1
            for r in range(i + 1, n):
                if M[r][i] != 0:
                    f = _fdiv(M[r][i], d)
                    row_r, row_i = M[r], M[i]
                    for c in range(i + 1, n):
                        row_r[c] -= f * row_i[c]
            i += 1
        else:
            p = -1
            q = -1
            for r in range(i, n):
                for c in range(r + 1, n):
                    if M[r][c] != 0:
                        p, q = r, c
                        break
                if p != -1:
                    break
            if p == -1:
                break
            if p != i:
                M[i], M[p] = M[p], M[i]
                for r in range(n):
                    M[r][i], M[r][p] = M[r][p], M[r][i]
                if q == i:
                    q = p
            if q != i + 1:
                M[i + 1], M[q] = M[q], M[i + 1]
                for r in range(n):
                    M[r][i + 1], M[r][q] = M[r][q], M[r][i + 1]
            # 2x2 hyperbolic pivot [[0, a], [a, 0]] with a != 0 has 1 pos and 1 neg eigenvalue
            a01 = M[i][i + 1]
            n_pos += 1
            n_neg += 1
            row0, row1 = M[i], M[i + 1]
            for r in range(i + 2, n):
                u0, u1 = M[r][i], M[r][i + 1]
                w0 = _fdiv(u1, a01)
                w1 = _fdiv(u0, a01)
                if w0 != 0 or w1 != 0:
                    row_r = M[r]
                    for c in range(i + 2, n):
                        row_r[c] -= w0 * row0[c] + w1 * row1[c]
            i += 2
    return (n_pos, n - n_pos - n_neg, n_neg)


def _build_klmn_edges_and_grid(l, m, N):
    edges = []
    grid_map = []
    for b in range(m):
        for c in range(N):
            edges.append((l + b, l + m + c))
            grid_map.append((b, c, "BC"))
    for a in range(l):
        for c in range(N):
            edges.append((a, l + m + c))
            grid_map.append((m + a, c, "AC"))
    for b in range(m):
        for a in range(l):
            edges.append((l + b, a))
            grid_map.append((b, N + a, "BA"))
    return edges, grid_map


def _build_J2_S2_exact(V, edges, pts):
    E = len(edges)
    rank_at_v = [{} for _ in range(V)]
    for v in range(V):
        nbr_pts = {}
        e_map = {}
        for ei, (a, b) in enumerate(edges):
            if a == v:
                nbr_pts[b] = pts[b]
                e_map[b] = ei
            elif b == v:
                nbr_pts[a] = pts[a]
                e_map[a] = ei
        order = cyclic_order_S2_exact(pts[v], nbr_pts)
        for r, nb in enumerate(order):
            rank_at_v[v][e_map[nb]] = r

    J2 = [[0] * E for _ in range(E)]
    cr = 0
    for i in range(E):
        u1, v1 = edges[i]
        for j in range(i + 1, E):
            u2, v2 = edges[j]
            sh = None
            if u1 == u2 or u1 == v2:
                sh = u1
            elif v1 == u2 or v1 == v2:
                sh = v1
            if sh is None:
                c = alg_cross_S2(pts[u1], pts[v1], pts[u2], pts[v2])
                if c != 0:
                    J2[i][j] = 2 * c
                    J2[j][i] = -2 * c
                    cr += 1
            else:
                eps1 = 1 if u1 == sh else -1
                eps2 = 1 if u2 == sh else -1
                sgn = 1 if rank_at_v[sh][j] > rank_at_v[sh][i] else -1
                val = eps1 * eps2 * sgn
                J2[i][j] = val
                J2[j][i] = -val

    # Verify exact cycle-intersection identity Z_1^T J2 Z_1 == 0
    adj = [[] for _ in range(V)]
    for ei, (u, v) in enumerate(edges):
        adj[u].append((v, ei, 1))
        adj[v].append((u, ei, -1))
    vis = [False] * V
    par = [None] * V
    vis[0] = True
    q = [0]
    tree = set()
    while q:
        u = q.pop(0)
        for v, ei, d in adj[u]:
            if not vis[v]:
                vis[v] = True
                par[v] = (u, ei, d)
                tree.add(ei)
                q.append(v)

    def path_vec(x):
        vec = [0] * E
        cur = x
        while cur != 0:
            p, ei, d = par[cur]
            vec[ei] -= d
            cur = p
        return vec

    cycles = []
    for ei, (u, v) in enumerate(edges):
        if ei not in tree:
            pv, pu = path_vec(v), path_vec(u)
            c = [pv[k] - pu[k] for k in range(E)]
            c[ei] += 1
            cycles.append(c)

    def check_J2(mat):
        for c1 in cycles:
            for c2 in cycles:
                s = 0
                for i in range(E):
                    if c1[i]:
                        ri = mat[i]
                        for j in range(E):
                            if c2[j] and ri[j]:
                                s += c1[i] * c2[j] * ri[j]
                if s != 0:
                    return False
        return True

    if not check_J2(J2):
        for i in range(E):
            u1, v1 = edges[i]
            for j in range(E):
                if i == j:
                    continue
                u2, v2 = edges[j]
                if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                    J2[i][j] = -J2[i][j]
        _check(check_J2(J2), "J2 failed Z_1^T J2 Z_1 == 0 in both sign conventions")
    return J2, cr


def _build_sym_phant_Q(l, s_n, t_n, degs):
    dx, du, dy, dv = degs
    mons = [(i, j, ip, jp) for i in range(dx + 1) for j in range(du + 1) for ip in range(dy + 1) for jp in range(dv + 1)]
    nmon = len(mons)
    midx = {mon: k for k, mon in enumerate(mons)}
    my = max(dx, dy)
    mv = max(du, dv)
    cons = []
    for a in range(l):
        for b in range(l):
            if a == b:
                continue
            sa, tb = s_n[a], t_n[b]
            for p_y in range(my + 1):
                for p_v in range(mv + 1):
                    row = [Fraction(0)] * nmon
                    if p_y <= dy and p_v <= dv:
                        for i in range(dx + 1):
                            for j in range(du + 1):
                                row[midx[(i, j, p_y, p_v)]] += (sa ** i) * (tb ** j)
                    if p_y <= dx and p_v <= du:
                        for ip in range(dy + 1):
                            for jp in range(dv + 1):
                                row[midx[(p_y, p_v, ip, jp)]] -= (sa ** ip) * (tb ** jp)
                    if any(v != 0 for v in row):
                        cons.append(row)
    return _nullspace_Q(cons, nmon)


def _build_S_conjd_Q(l, s_n, t_n, degs):
    dx, du, dy, dv = degs
    l1 = _floor_div(l, 2)
    A1 = list(range(l1))
    A2 = list(range(l1, l))
    mons = [(i, j, ip, jp) for i in range(dx + 1) for j in range(du + 1) for ip in range(dy + 1) for jp in range(dv + 1)]
    nmon = len(mons)
    midx = {mon: k for k, mon in enumerate(mons)}
    cons = []
    for a in A1:
        sa, ta = s_n[a], t_n[a]
        for i in range(dx + 1):
            for jp in range(dv + 1):
                row = [Fraction(0)] * nmon
                for j in range(du + 1):
                    for ip in range(dy + 1):
                        row[midx[(i, j, ip, jp)]] = (ta ** j) * (sa ** ip)
                cons.append(row)
        for b in range(l):
            if b == a:
                continue
            tb = t_n[b]
            for i in range(dx + 1):
                for j in range(du + 1):
                    row = [Fraction(0)] * nmon
                    for ip in range(dy + 1):
                        for jp in range(dv + 1):
                            row[midx[(i, j, ip, jp)]] = (sa ** ip) * (tb ** jp)
                    cons.append(row)
    for a in A2:
        sa, ta = s_n[a], t_n[a]
        for j in range(du + 1):
            for ip in range(dy + 1):
                row = [Fraction(0)] * nmon
                for i in range(dx + 1):
                    for jp in range(dv + 1):
                        row[midx[(i, j, ip, jp)]] = (sa ** i) * (ta ** jp)
                cons.append(row)
        for b in range(l):
            if b == a:
                continue
            tb = t_n[b]
            for ip in range(dy + 1):
                for jp in range(dv + 1):
                    row = [Fraction(0)] * nmon
                    for i in range(dx + 1):
                        for j in range(du + 1):
                            row[midx[(i, j, ip, jp)]] = (sa ** i) * (tb ** j)
                    cons.append(row)
    return _nullspace_Q(cons, nmon)


def _eval_exact_Q_space(l, m, N, edges, grid_map, J2, U_n, s_n, W_n, t_n, degs, basis, use_delta, check_cycle=False):
    dx, du, dy, dv = degs
    mons = [(i, j, ip, jp) for i in range(dx + 1) for j in range(du + 1) for ip in range(dy + 1) for jp in range(dv + 1)]
    Bplus = U_n + s_n
    Cplus = W_n + t_n
    wB = _lagrange_weights_Q(Bplus)
    wC = _lagrange_weights_Q(Cplus)
    E = len(edges)
    ecoord = [(Bplus[r], Cplus[c], wB[r] * wC[c]) for (r, c, _) in grid_map]
    dimS = len(basis)

    if check_cycle:
        # Full symmetric bilinear cycle-validity check over ALL basis pairs (r, s) on ALL nonzero J2 pairs
        nz_pairs = []
        for ei in range(E):
            x1, w1, lam1 = ecoord[ei]
            for fi in range(E):
                jv = J2[ei][fi]
                if jv == 0:
                    continue
                x2, w2, lam2 = ecoord[fi]
                dlt = (x1 - x2) * (w1 - w2) if use_delta else Fraction(1)
                wt = lam1 * lam2 * dlt * Fraction(jv, 2)
                xp = [Fraction(1)] * (dx + 1)
                for k in range(1, dx + 1):
                    xp[k] = xp[k - 1] * x1
                up = [Fraction(1)] * (du + 1)
                for k in range(1, du + 1):
                    up[k] = up[k - 1] * w1
                yp = [Fraction(1)] * (dy + 1)
                for k in range(1, dy + 1):
                    yp[k] = yp[k - 1] * x2
                vp = [Fraction(1)] * (dv + 1)
                for k in range(1, dv + 1):
                    vp[k] = vp[k - 1] * w2
                mvals = [xp[i] * up[j] * yp[ip] * vp[jp] for (i, j, ip, jp) in mons]
                bvals = []
                for bvec in basis:
                    acc = Fraction(0)
                    for midx_i, c in enumerate(bvec):
                        if c != 0:
                            acc += c * mvals[midx_i]
                    bvals.append(acc)
                nz_pairs.append((wt, bvals))
        for r in range(dimS):
            for s in range(r, dimS):
                tot = Fraction(0)
                for wt, bvals in nz_pairs:
                    if bvals[r] != 0 and bvals[s] != 0:
                        tot += wt * bvals[r] * bvals[s]
                _check(tot == 0, "Exact-Q full bilinear cycle residual nonzero at (%d,%d): %s" % (r, s, tot))

    crossings = []
    for ei in range(E):
        u1, v1 = edges[ei]
        for fi in range(E):
            jv = J2[ei][fi]
            if jv == 0:
                continue
            u2, v2 = edges[fi]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            x1, w1, lam1 = ecoord[ei]
            x2, w2, lam2 = ecoord[fi]
            dlt = (x1 - x2) * (w1 - w2) if use_delta else Fraction(1)
            crossings.append((x1, w1, x2, w2, lam1 * lam2 * dlt * Fraction(jv, 2)))
    nX = len(crossings)
    E_mat = [[Fraction(0)] * nX for _ in range(dimS)]
    for ci, (x1, w1, x2, w2, _) in enumerate(crossings):
        xp = [Fraction(1)] * (dx + 1)
        for k in range(1, dx + 1):
            xp[k] = xp[k - 1] * x1
        up = [Fraction(1)] * (du + 1)
        for k in range(1, du + 1):
            up[k] = up[k - 1] * w1
        yp = [Fraction(1)] * (dy + 1)
        for k in range(1, dy + 1):
            yp[k] = yp[k - 1] * x2
        vp = [Fraction(1)] * (dv + 1)
        for k in range(1, dv + 1):
            vp[k] = vp[k - 1] * w2
        mvals = [xp[i] * up[j] * yp[ip] * vp[jp] for (i, j, ip, jp) in mons]
        for bi, bv in enumerate(basis):
            acc = Fraction(0)
            for midx_i, c in enumerate(bv):
                if c != 0:
                    acc += c * mvals[midx_i]
            E_mat[bi][ci] = acc

    ind_rows = _row_basis_Q(E_mat)
    rk_ev = len(ind_rows)
    Q_im = [[Fraction(0)] * rk_ev for _ in range(rk_ev)]
    for r in range(rk_ev):
        er = E_mat[ind_rows[r]]
        for c in range(r, rk_ev):
            ec = E_mat[ind_rows[c]]
            acc = Fraction(0)
            for k in range(nX):
                if er[k] != 0 and ec[k] != 0:
                    acc += crossings[k][4] * er[k] * ec[k]
            Q_im[r][c] = acc
            Q_im[c][r] = acc
    return rk_ev, _sylvester_inertia_Q(Q_im), Q_im


def verify_section1_real_sdp_barrier():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 1 (BARRIER IX.1): REAL-FIELD P^2*Delta SDP MIRROR COLLAPSE & EXACT-Q INERTIA")
    print("=" * 88)

    edges333, gm333 = _build_klmn_edges_and_grid(3, 3, 3)
    A, B, C = make_oct6_S2(3, 3, 3, split_A=(1, 2), A_tang=(0, -7, 11))
    pts333 = A + B + C
    J2_opt, cr_opt = _build_J2_S2_exact(9, edges333, pts333)
    _check(cr_opt == 15, "Harborth_S2_opt K_{3,3,3} cr=%d != 15" % cr_opt)

    # Mirror reflection Dbar = reflect(D) across z=0 -> J_{Dbar} == -J_D on ALL independent edge pairs => q_{Dbar} == -q_D!
    pts333_mir = [(x, y, -z) for (x, y, z) in pts333]
    J2_mir, cr_mir = _build_J2_S2_exact(9, edges333, pts333_mir)
    _check(cr_mir == 15, "Mirror drawing cr mismatch")
    for i in range(27):
        u1, v1 = edges333[i]
        for j in range(27):
            u2, v2 = edges333[j]
            if u1 != u2 and u1 != v2 and v1 != u2 and v1 != v2:
                _check(J2_mir[i][j] == -J2_opt[i][j], "Mirror reflection did not negate independent J_D entry (%d,%d)!" % (i, j))

    U3 = [Fraction(-2), Fraction(-1), Fraction(0)]
    s3 = [Fraction(1), Fraction(2), Fraction(3)]
    W3 = [Fraction(-3), Fraction(-1), Fraction(1)]
    t3 = [Fraction(2), Fraction(4), Fraction(5)]

    # Verify q_{Dbar} == -q_D explicitly on full 36-dim V_grid P_{(2,2,1,1)}!
    id36 = [[Fraction(1 if i == j else 0) for j in range(36)] for i in range(36)]
    rk36, in36, Q36 = _eval_exact_Q_space(3, 3, 3, edges333, gm333, J2_opt, U3, s3, W3, t3, (2, 2, 1, 1), id36, use_delta=False)
    rk36m, in36m, Q36m = _eval_exact_Q_space(3, 3, 3, edges333, gm333, J2_mir, U3, s3, W3, t3, (2, 2, 1, 1), id36, use_delta=False)
    _check(rk36 == 28 and in36 == (13, 0, 15), "V_grid(36) K_{3,3,3} inertia mismatch: %s" % (in36,))
    _check(rk36m == 28 and in36m == (15, 0, 13), "Mirror V_grid(36) inertia mismatch: %s" % (in36m,))
    _check(all(Q36m[r][c] == -Q36[r][c] for r in range(28) for c in range(28)), "q_{Dbar} != -q_D!")
    print("  [PASS] 3-Line Mirror-Reflection Collapse Theorem: J_{Dbar} == -J_D on independent pairs => q_{Dbar} == -q_D identically (28x28 exact-Q);")
    print("         V_grid(36) on Harborth K_{3,3,3} (cr=15): rk(E_D)=28/36, image inertia=(+13, 0, -15) vs mirror (+15, 0, -13); max_inj(q>=0)=13 < 15!")

    # Full 16-dim P_{(1,1,1,1)} [Delta_full]
    id16 = [[Fraction(1 if i == j else 0) for j in range(16)] for i in range(16)]
    rk16, in16, _ = _eval_exact_Q_space(3, 3, 3, edges333, gm333, J2_opt, U3, s3, W3, t3, (1, 1, 1, 1), id16, use_delta=True)
    _check(rk16 == 15 and in16 == (6, 3, 6), "P_{(1,1,1,1)} inertia mismatch: %s" % (in16,))
    print("  [PASS] Full 16-dim P_{(1,1,1,1)} [Delta_full] K_{3,3,3}: rk(E_D)=15/16, image inertia=(+6, 0:3, -6), max_inj=9 < 15!")

    # Cycle-valid S_{sym-phant} in P_{(1,1,1,1)} [Delta_full] (dim=10, rk(E_D)=9)
    S_sp16 = _build_sym_phant_Q(3, s3, t3, (1, 1, 1, 1))
    _check(len(S_sp16) == 10, "S_{sym-phant} dim != 10")
    rk_sp, in_sp, _ = _eval_exact_Q_space(3, 3, 3, edges333, gm333, J2_opt, U3, s3, W3, t3, (1, 1, 1, 1), S_sp16, use_delta=True, check_cycle=True)
    _check(rk_sp == 9 and in_sp == (0, 9, 0), "S_{sym-phant} inertia mismatch: %s" % (in_sp,))
    print("  [PASS] Cycle-valid S_{sym-phant}(10) [Delta_full] K_{3,3,3}: full 10x10 bilinear cycle residual=0, rk(E_D)=9/10, image inertia=(0, 9, 0), max_inj=9 < 15!")

    # Real Conjecture-D S(3,3,3) (dim=8) & S(3,3,4) (dim=17)
    S_cd333 = _build_S_conjd_Q(3, s3, t3, (2, 2, 1, 1))
    _check(len(S_cd333) == 8, "S(3,3,3) dim != 8")
    rk_cd3, in_cd3, _ = _eval_exact_Q_space(3, 3, 3, edges333, gm333, J2_opt, U3, s3, W3, t3, (2, 2, 1, 1), S_cd333, use_delta=False)
    _check(rk_cd3 == 8 and in_cd3 == (6, 0, 2), "S(3,3,3) inertia mismatch: %s" % (in_cd3,))
    print("  [PASS] Conjecture-D S(3,3,3) (dim=8) [P^2, Delta=1]: rk(E_D)=8/8, image inertia=(+6, 0, -2), max_inj=6 < 15!")

    edges334, gm334 = _build_klmn_edges_and_grid(3, 3, 4)
    A4, B4, C4 = make_oct6_S2(3, 3, 4, split_A=(1, 2), A_tang=(0, -7, 11))
    J2_334, cr_334 = _build_J2_S2_exact(10, edges334, A4 + B4 + C4)
    _check(cr_334 == 25, "Harborth_S2_opt K_{3,3,4} cr != 25")
    W4 = [Fraction(-3), Fraction(-2), Fraction(-1), Fraction(0)]
    t4 = [Fraction(1), Fraction(2), Fraction(3)]
    S_cd334 = _build_S_conjd_Q(3, s3, t4, (2, 2, 1, 2))
    _check(len(S_cd334) == 17, "S(3,3,4) dim != 17")
    rk_cd4, in_cd4, _ = _eval_exact_Q_space(3, 3, 4, edges334, gm334, J2_334, U3, s3, W4, t4, (2, 2, 1, 2), S_cd334, use_delta=False)
    _check(rk_cd4 == 17 and in_cd4 == (8, 0, 9), "S(3,3,4) inertia mismatch: %s" % (in_cd4,))
    print("  [PASS] Conjecture-D S(3,3,4) (dim=17) [P^2, Delta=1] (H=25): rk(E_D)=17/17, image inertia=(+8, 0, -9), max_inj(q>=0)=8 < 25!")

    # Type-graded 3-axis 9-block (Delta=1, 100% cycle-valid) on K_{3,3,3} (dim=9) and K_{3,3,4} (dim=25)
    for m, N, exp_H, J2_cur, edges_cur, exp_dim, exp_rk, exp_in in (
        (3, 3, 15, J2_opt, edges333, 9, 9, (3, 3, 3)),
        (3, 4, 25, J2_334, edges334, 25, 21, (8, 5, 8)),
    ):
        l = 3
        tn = [Fraction(k - 1) for k in range(l)]
        xn = [Fraction(k - 1) for k in range(m)]
        un = [Fraction(k - 1) for k in range(N)]
        wt, wx, wu = _lagrange_weights_Q(tn), _lagrange_weights_Q(xn), _lagrange_weights_Q(un)
        einfo = []
        for u, v in edges_cur:
            if u >= l and v >= l + m:
                einfo.append(("BC", xn[u - l], un[v - l - m], wx[u - l] * wu[v - l - m]))
            elif u < l and v >= l + m:
                einfo.append(("AC", tn[u], un[v - l - m], wt[u] * wu[v - l - m]))
            else:
                einfo.append(("AB", tn[v], xn[u - l], wt[v] * wx[u - l]))
        dt, dx, du = _floor_div(l - 2, 2), _floor_div(m - 2, 2), _floor_div(N - 2, 2)
        bdefs = (
            (("AB", "AB"), (dt, dx, dt, dx)), (("AC", "AC"), (dt, du, dt, du)), (("BC", "BC"), (dx, du, dx, du)),
            (("AB", "AC"), (dt, dx, dt, du)), (("AC", "AB"), (dt, du, dt, dx)),
            (("AB", "BC"), (dt, dx, dx, du)), (("BC", "AB"), (dx, du, dt, dx)),
            (("AC", "BC"), (dt, du, dx, du)), (("BC", "AC"), (dx, du, dt, du)),
        )
        specs = [(t1, t2, i0, i1, i2, i3) for (t1, t2), (d0, d1, d2, d3) in bdefs
                 for i0 in range(d0 + 1) for i1 in range(d1 + 1) for i2 in range(d2 + 1) for i3 in range(d3 + 1)]
        _check(len(specs) == exp_dim, "9-block dim mismatch")
        E = len(edges_cur)
        # Full symmetric bilinear cycle residual check across ALL basis pairs (r, s)
        blk_idx = {}
        for bi, (bt1, bt2, i0, i1, i2, i3) in enumerate(specs):
            blk_idx.setdefault((bt1, bt2), []).append((bi, i0, i1, i2, i3))
        full_nz = []
        crossings = []
        for ei in range(E):
            u1, v1 = edges_cur[ei]
            et1, a1, b1, lam1 = einfo[ei]
            for fi in range(E):
                jv = J2_cur[ei][fi]
                if jv == 0:
                    continue
                et2, a2, b2, lam2 = einfo[fi]
                wt = lam1 * lam2 * Fraction(jv, 2)
                b_entries = []
                for bi, i0, i1, i2, i3 in blk_idx.get((et1, et2), ()):
                    val = (a1 ** i0) * (b1 ** i1) * (a2 ** i2) * (b2 ** i3)
                    if val != 0:
                        b_entries.append((bi, val))
                if b_entries:
                    full_nz.append((wt, b_entries))
                u2, v2 = edges_cur[fi]
                if u1 != u2 and u1 != v2 and v1 != u2 and v1 != v2:
                    crossings.append((et1, a1, b1, et2, a2, b2, wt))
        pair_res = [[Fraction(0)] * exp_dim for _ in range(exp_dim)]
        for wt, b_entries in full_nz:
            for idx_a in range(len(b_entries)):
                bi, vi = b_entries[idx_a]
                for idx_b in range(idx_a, len(b_entries)):
                    bj, vj = b_entries[idx_b]
                    pair_res[bi][bj] += wt * vi * vj
        for r in range(exp_dim):
            for s in range(r, exp_dim):
                _check(pair_res[r][s] == 0, "9-block full bilinear cycle residual != 0 at (%d,%d)" % (r, s))
        nX = len(crossings)
        E_mat = [[Fraction(0)] * nX for _ in range(exp_dim)]
        for ci, (et1, a1, b1, et2, a2, b2, _) in enumerate(crossings):
            for bi, (bt1, bt2, i0, i1, i2, i3) in enumerate(specs):
                if et1 == bt1 and et2 == bt2:
                    E_mat[bi][ci] = (a1 ** i0) * (b1 ** i1) * (a2 ** i2) * (b2 ** i3)
        ind_r = _row_basis_Q(E_mat)
        rk = len(ind_r)
        Q_im = [[Fraction(0)] * rk for _ in range(rk)]
        for r in range(rk):
            er = E_mat[ind_r[r]]
            for c in range(r, rk):
                ec = E_mat[ind_r[c]]
                acc = sum(crossings[k][6] * er[k] * ec[k] for k in range(nX) if er[k] != 0 and ec[k] != 0)
                Q_im[r][c] = acc
                Q_im[c][r] = acc
        inert = _sylvester_inertia_Q(Q_im)
        _check(rk == exp_rk and inert == exp_in, "9-block K_{3,%d,%d} mismatch: rk=%d inert=%s" % (m, N, rk, inert))
        print("  [PASS] Type-graded 3-axis 9-block K_{3,%d,%d} (dim=%d, H=%d): full %dx%d bilinear cycle res=0, rk(E_D)=%d/%d, image inertia=%s, max_inj=%d < %d!" % (
            m, N, exp_dim, exp_H, exp_dim, exp_dim, rk, exp_dim, inert, inert[0] + inert[1], exp_H
        ))

    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("  [SECTION 1 PASSED in %d ms]\n" % dt_ms, flush=True)


# ===========================================================================
# SECTION 2: BARRIER IX.2 — RAW (JRC) R_A + R_B + R_C - X >= H FALSIFICATION
# ===========================================================================
def _woodall_dist(p, q):
    """Exact Woodall cyclic-transposition anti-distance D_s(p, q) = min_{a,b} inv(rel_rev)."""
    s = len(p)
    pos_p = {v: i for i, v in enumerate(p)}
    # Reverse of q in coordinates of p
    q_rev = [pos_p[v] for v in reversed(q)]
    best = s * s
    for sh in range(s):
        rot = q_rev[sh:] + q_rev[:sh]
        for a in range(s):
            arr = [(x - a) % s for x in rot]
            inv = 0
            for i in range(s):
                ai = arr[i]
                for j in range(i + 1, s):
                    if ai > arr[j]:
                        inv += 1
            if inv < best:
                best = inv
    return best


def _f2_parity_cut_bound(p, q):
    """Exact F_2 parity-cut lower bound d_cut(p, q) on K_{2, s}."""
    s = len(p)
    # Linear orders rooted at element p[0]
    anchor = p[0]
    lp = p[1:]
    i0q = q.index(anchor)
    lq = q[i0q + 1:] + q[:i0q]
    pos_p = {v: i for i, v in enumerate(lp)}
    pos_q = {v: i for i, v in enumerate(lq)}
    elems = list(lp)
    # Build fundamental-triangle parity vector on K_{s-1} edges (u < v in elems)
    edges_m = [(i, j) for i in range(s - 1) for j in range(i + 1, s - 1)]
    qd = 0
    for ei, (i, j) in enumerate(edges_m):
        u, v = elems[i], elems[j]
        # Same cyclic orientation of (0, u, v) in p and q => bit 1 in (q_p ^ q_q ^ c_diag)
        bit_p = 1 if pos_p[u] < pos_p[v] else 0
        bit_q = 1 if pos_q[u] < pos_q[v] else 0
        if bit_p == bit_q:
            qd |= 1 << ei
    best = s * s
    for msk in range(1 << (s - 1)):
        pc = _popcount(msk)
        cm = 0
        for ei, (i, j) in enumerate(edges_m):
            if ((msk >> i) & 1) != ((msk >> j) & 1):
                cm |= 1 << ei
        val = pc + _popcount(qd ^ cm)
        if val < best:
            best = val
    return best


def _eval_jrc(l, m, n, edges, cross_pairs, rots):
    parts = (list(range(0, l)), list(range(l, l + m)), list(range(l + m, l + m + n)))
    of = [0] * l + [1] * m + [2] * n
    # Partition crossings into pure X and mixed T, plus per-same-part pair c_{uv}
    X = 0
    T = 0
    pair_c = {}
    for ei, ej in cross_pairs:
        u1, v1 = edges[ei]
        u2, v2 = edges[ej]
        cols = sorted((of[u1], of[v1], of[u2], of[v2]))
        if cols[0] == cols[1] and cols[2] == cols[3]:
            X += 1
        else:
            T += 1
        by_p = [[], [], []]
        for v in (u1, v1, u2, v2):
            by_p[of[v]].append(v)
        for p in range(3):
            if len(by_p[p]) == 2:
                a, b = sorted(by_p[p])
                pair_c[(p, a, b)] = pair_c.get((p, a, b), 0) + 1
    R = [0, 0, 0]
    R_peel = [0, 0, 0]
    R_cut = [0, 0, 0]
    C_part = [0, 0, 0]
    for p in range(3):
        s_deg = (l + m + n) - len(parts[p])
        for u, v in itertools.combinations(parts[p], 2):
            c_uv = pair_c.get((p, u, v), 0)
            dw = _woodall_dist(rots[u], rots[v])
            dc = _f2_parity_cut_bound(rots[u], rots[v])
            _check(c_uv >= dw and dw >= dc, "Woodall/F2 bound violated: c=%d dw=%d dc=%d" % (c_uv, dw, dc))
            if (s_deg & 1) == 1:
                _check(((c_uv - dw) & 1) == 0, "Odd-degree Woodall parity mismatch")
            R[p] += dw
            R_peel[p] += max(1, dw)
            R_cut[p] += dc
            C_part[p] += c_uv
    cr = len(cross_pairs)
    _check(cr == X + T and sum(C_part) == 2 * X + T, "Crossing identity C_A+C_B+C_C == 2X+T failed")
    Hv = H_tri(l, m, n)
    Delta = tuple(C_part[p] - R[p] for p in range(3))
    gap = sum(R) - X - Hv
    _check(gap == (cr - Hv) - sum(Delta), "Exact gap identity failed")
    return {
        "cr": cr, "H": Hv, "X": X, "R": tuple(R), "C": tuple(C_part), "Delta": Delta,
        "gap": gap, "gap_peel": sum(R_peel) - X - Hv, "gap_cut": sum(R_cut) - X - Hv,
    }


def verify_section2_jrc_falsification():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 2 (BARRIER IX.2): RAW (JRC) R_A + R_B + R_C - X >= H FALSIFICATION")
    print("=" * 88)

    # 2a. Verify Woodall's closed-form formula against exact BFS on Z_s for s = 4, 5, 6 (6 + 24 + 120 = 150 perms)
    for s in (4, 5, 6):
        id_p = tuple(range(s))
        rev_p = tuple([0] + list(range(s - 1, 0, -1)))
        dist = {rev_p: 0}
        dq = collections.deque([rev_p])
        while dq:
            cur = dq.popleft()
            dc = dist[cur]
            for i in range(s):
                j = (i + 1) % s
                nxt = list(cur)
                nxt[i], nxt[j] = nxt[j], nxt[i]
                z0 = nxt.index(0)
                t = tuple(nxt[z0:] + nxt[:z0])
                if t not in dist:
                    dist[t] = dc + 1
                    dq.append(t)
        _check(len(dist) == math.factorial(s - 1), "BFS size mismatch for s=%d" % s)
        for p, d_bfs in dist.items():
            _check(_woodall_dist(id_p, p) == d_bfs, "Woodall formula != BFS at s=%d" % s)
    print("  [PASS] Woodall D_s formula verified 100% exact against BFS across all 150 cyclic orders (s=4,5,6)!")

    # 2b. Positive tightness check on optimal Harborth straight-line K_{3,3,3} (H=15) & K_{3,3,4} (H=25)
    for l, m, n in ((3, 3, 3), (3, 3, 4)):
        pts = make_int_harborth_rect(l, m, n)
        of = [0] * l + [1] * m + [2] * n
        edges = [(u, v) for u in range(l + m + n) for v in range(u + 1, l + m + n) if of[u] != of[v]]
        cp = check_general_position_2d(pts, edges)
        rots = []
        for v in range(l + m + n):
            nbrs = {u: pts[u] for u in range(l + m + n) if of[u] != of[v]}
            rots.append(tuple(cyclic_order_2D_exact(pts[v], nbrs)))
        res = _eval_jrc(l, m, n, edges, cp, rots)
        _check(res["cr"] == res["H"] and res["Delta"] == (0, 0, 0) and res["gap"] == 0, "Harborth tightness failed")
    print("  [PASS] Optimal Harborth_6ray K_{3,3,3} (H=15) & K_{3,3,4} (H=25): exact Delta=(0,0,0), gap=0!")

    # 2c. Counterexample 1: 2-page book K_{2,2,3} (H=2) -> gap=-5, g_peel=-1, g_cut=-5, R_tot-X=-3 < 0 < 2!
    spine_223 = (2, 3, 5, 6, 0, 1, 4)
    page0_223 = {(0, 2), (0, 5), (1, 3), (1, 4), (1, 6), (2, 6)}
    of223 = [0, 0, 1, 1, 2, 2, 2]
    edges223 = [(u, v) for u in range(7) for v in range(u + 1, 7) if of223[u] != of223[v]]
    pos223 = {v: i for i, v in enumerate(spine_223)}
    cp223 = []
    for ei in range(len(edges223)):
        u1, v1 = edges223[ei]
        p1 = 0 if (u1, v1) in page0_223 else 1
        a1, b1 = sorted((pos223[u1], pos223[v1]))
        for ej in range(ei + 1, len(edges223)):
            u2, v2 = edges223[ej]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            p2 = 0 if (u2, v2) in page0_223 else 1
            if p1 == p2:
                a2, b2 = sorted((pos223[u2], pos223[v2]))
                if (a1 < a2 < b1 < b2) or (a2 < a1 < b2 < b1):
                    cp223.append((ei, ej))
    rots223 = []
    for v in range(7):
        pv = pos223[v]
        ur, ul, ll, lr = [], [], [], []
        for u in range(7):
            if of223[u] == of223[v]:
                continue
            e = (u, v) if u < v else (v, u)
            pg = 0 if e in page0_223 else 1
            pu = pos223[u]
            if pg == 0:
                (ur if pu > pv else ul).append((pu, u))
            else:
                (ll if pu < pv else lr).append((pu, u))
        ur.sort(key=lambda x: x[0])
        ul.sort(key=lambda x: x[0])
        ll.sort(key=lambda x: -x[0])
        lr.sort(key=lambda x: -x[0])
        rots223.append(tuple(u for _, u in ur + ul + ll + lr))
    r223 = _eval_jrc(2, 2, 3, edges223, cp223, rots223)
    _check(r223["gap"] == -5 and r223["gap_peel"] == -1 and r223["gap_cut"] == -5, "2-page K_{2,2,3} mismatch: %s" % r223)
    print("  [PASS] 2-Page K_{2,2,3} (H=2): cr=13, X=5, R=(0,0,2), Delta=(6,6,4) => R_tot-X=-3 < 0 < 2 | gap=-5, g_peel=-1, g_cut=-5!")

    # 2d. Counterexample 2: 2D straight-line K_{3,3,3} (H=15) -> gap=-6, g_peel=-6, g_cut=-6!
    pts_2d = (
        (-62, 31), (-38, -56), (-45, -42),
        (-23, -38), (-11, 25), (2, -32),
        (58, -72), (73, 2), (19, 37),
    )
    of333 = [0, 0, 0, 1, 1, 1, 2, 2, 2]
    edges333 = [(u, v) for u in range(9) for v in range(u + 1, 9) if of333[u] != of333[v]]
    cp_2d = check_general_position_2d(pts_2d, edges333)
    rots_2d = [tuple(cyclic_order_2D_exact(pts_2d[v], {u: pts_2d[u] for u in range(9) if of333[u] != of333[v]})) for v in range(9)]
    r_2d = _eval_jrc(3, 3, 3, edges333, cp_2d, rots_2d)
    _check(r_2d["gap"] == -6 and r_2d["gap_peel"] == -6 and r_2d["gap_cut"] == -6, "2D K_{3,3,3} mismatch: %s" % r_2d)
    print("  [PASS] 2D Straight-Line K_{3,3,3} (H=15, 0 collinear, 0 triple cr): cr=62, X=23, R=(7,18,7), Delta=(26,1,26) => gap=-6, g_peel=-6, g_cut=-6!")

    # 2e. Counterexample 3: S^2 spherical geodesic K_{3,3,3} (H=15) -> gap=-3, g_peel=-1, g_cut=-3!
    pts_s2 = (
        (11, -22, 95), (43, 26, -49), (-36, 11, 98),
        (-3, 33, 45), (26, 95, 86), (-47, -45, 46),
        (-77, 118, 48), (19, 28, -61), (107, 63, 19),
    )
    for i, j, k in itertools.combinations(range(9), 3):
        _check(det3(pts_s2[i], pts_s2[j], pts_s2[k]) != 0, "Coplanar triple in S^2 JRC witness")
    cp_s2 = []
    for ei in range(len(edges333)):
        u1, v1 = edges333[ei]
        for ej in range(ei + 1, len(edges333)):
            u2, v2 = edges333[ej]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            if alg_cross_S2(pts_s2[u1], pts_s2[v1], pts_s2[u2], pts_s2[v2]) != 0:
                cp_s2.append((ei, ej))
    rots_s2 = [tuple(cyclic_order_S2_exact(pts_s2[v], {u: pts_s2[u] for u in range(9) if of333[u] != of333[v]})) for v in range(9)]
    r_s2 = _eval_jrc(3, 3, 3, edges333, cp_s2, rots_s2)
    _check(r_s2["gap"] == -3 and r_s2["gap_peel"] == -1 and r_s2["gap_cut"] == -3, "S^2 K_{3,3,3} mismatch: %s" % r_s2)
    print("  [PASS] S^2 Spherical Geodesic K_{3,3,3} (H=15, 0 coplanar): cr=22, X=7, R=(6,6,7), Delta=(6,0,4) => gap=-3, g_peel=-1, g_cut=-3!")

    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("  [SECTION 2 PASSED in %d ms]\n" % dt_ms, flush=True)


# ===========================================================================
# SECTION 3: BARRIER IX.3 — l=3 PHANTOM-ROUTING FAILURE & K_{1^l,m,n} SHORTFALL
# ===========================================================================
def _exact_phantom_routing_cost(pts, l, m, n):
    """100% exact-Q (Fraction, zero atan2, zero float) planarization dual & optimal split-gap routing."""
    A = list(range(0, l))
    B = list(range(l, l + m))
    C = list(range(l + m, l + m + n))
    V = l + m + n
    edges = [(u, v) for u in A for v in B] + [(u, v) for u in A for v in C] + [(u, v) for u in B for v in C]
    n_e = len(edges)
    # Verify general position & compute exact rational crossing points
    edge_pts = [[(Fraction(0), edges[e][0]), (Fraction(1), edges[e][1])] for e in range(n_e)]
    node_coords = {v: (Fraction(pts[v][0]), Fraction(pts[v][1])) for v in range(V)}
    next_id = V
    cr = 0
    seen_cross = set()
    for i in range(n_e):
        u1, v1 = edges[i]
        p1, p2 = pts[u1], pts[v1]
        for j in range(i + 1, n_e):
            u2, v2 = edges[j]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            p3, p4 = pts[u2], pts[v2]
            o1 = orient2(p1, p2, p3)
            o2 = orient2(p1, p2, p4)
            o3 = orient2(p3, p4, p1)
            o4 = orient2(p3, p4, p2)
            _check(o1 != 0 and o2 != 0 and o3 != 0 and o4 != 0, "Collinear triple in phantom-routing drawing")
            if (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0):
                dx1, dy1 = p2[0] - p1[0], p2[1] - p1[1]
                dx2, dy2 = p4[0] - p3[0], p4[1] - p3[1]
                den = dx1 * dy2 - dy1 * dx2
                t1 = Fraction((p3[0] - p1[0]) * dy2 - (p3[1] - p1[1]) * dx2, den)
                t2 = Fraction((p3[0] - p1[0]) * dy1 - (p3[1] - p1[1]) * dx1, den)
                ix = Fraction(p1[0]) + t1 * dx1
                iy = Fraction(p1[1]) + t1 * dy1
                _check((ix, iy) not in seen_cross, "Triple crossing in phantom-routing drawing")
                seen_cross.add((ix, iy))
                cr += 1
                nid = next_id
                next_id += 1
                node_coords[nid] = (ix, iy)
                edge_pts[i].append((t1, nid))
                edge_pts[j].append((t2, nid))

    adj = collections.defaultdict(list)
    he_edge_id = {}
    for ei in range(n_e):
        ep = sorted(edge_pts[ei], key=lambda x: x[0])
        for k in range(len(ep) - 1):
            a, b = ep[k][1], ep[k + 1][1]
            adj[a].append(b)
            adj[b].append(a)
            he_edge_id[(a, b)] = ei
            he_edge_id[(b, a)] = ei

    rot = {}
    rot_idx = {}
    for u, nbrs in adj.items():
        nbr_map = {w: node_coords[w] for w in nbrs}
        nbrs_s = cyclic_order_2D_exact(node_coords[u], nbr_map)
        rot[u] = nbrs_s
        rot_idx[u] = {w: idx for idx, w in enumerate(nbrs_s)}

    he_face = {}
    faces = []
    for u in adj:
        for v in adj[u]:
            if (u, v) in he_face:
                continue
            fid = len(faces)
            cyc = []
            cu, cv = u, v
            while (cu, cv) not in he_face:
                he_face[(cu, cv)] = fid
                cyc.append((cu, cv))
                r = rot[cv]
                ni = (rot_idx[cv][cu] - 1) % len(r)
                cu, cv = cv, r[ni]
            faces.append(cyc)

    # Euler V_p - E_p + F_p == 2 check on planarization!
    V_p = len(adj)
    E_p = _div_exact(sum(len(v) for v in adj.values()), 2)
    F_p = len(faces)
    _check(V_p - E_p + F_p == 2, "Planarization Euler check failed: %d - %d + %d != 2" % (V_p, E_p, F_p))

    dual_adj = collections.defaultdict(list)
    for fid, cyc in enumerate(faces):
        for u, v in cyc:
            ofid = he_face[(v, u)]
            if ofid != fid:
                dual_adj[fid].append((ofid, he_edge_id[(u, v)]))

    gap_face = {}
    loc_table = {}
    for a in A:
        k = len(rot[a])
        gap_face[a] = [he_face[(a, rot[a][(i - 1) % k])] for i in range(k)]
        cols = []
        for w in rot[a]:
            ei = he_edge_id[(a, w)]
            other = edges[ei][1] if edges[ei][0] == a else edges[ei][0]
            cols.append("R" if other in B else "B")
        lt = [[0] * k for _ in range(k)]
        for gB in range(k):
            for step in range(k):
                gC = (gB + step) % k
                c1 = 0
                reds = 0
                idx = gB
                for _ in range(step):
                    if cols[idx] == "R":
                        reds += 1
                    else:
                        c1 += reds
                    idx = (idx + 1) % k
                c2 = 0
                reds = 0
                idx = (gB - 1) % k
                for _ in range(k - step):
                    if cols[idx] == "R":
                        reds += 1
                    else:
                        c2 += reds
                    idx = (idx - 1) % k
                lt[gB][gC] = c1 + c2
        loc_table[a] = lt

    edge_inc = {}
    for a in A:
        edge_inc[(a, "B")] = {ei for ei, (x, y) in enumerate(edges) if (x == a and y in B) or (y == a and x in B)}
        edge_inc[(a, "C")] = {ei for ei, (x, y) in enumerate(edges) if (x == a and y in C) or (y == a and x in C)}

    def face_bfs(start_f, forb):
        dist = {start_f: 0}
        pq = [(0, start_f)]
        while pq:
            d, f = heapq.heappop(pq)
            if d > dist[f]:
                continue
            for nf, eid in dual_adj[f]:
                if eid in forb:
                    continue
                nd = d + 1
                if nd < dist.get(nf, 10 ** 9):
                    dist[nf] = nd
                    heapq.heappush(pq, (nd, nf))
        return dist

    pair_dist = {}
    for ai in A:
        for aj in A:
            if ai == aj:
                continue
            forb = edge_inc[(ai, "C")] | edge_inc[(aj, "B")]
            mat = [[10 ** 9] * len(rot[aj]) for _ in range(len(rot[ai]))]
            cache_bfs = {}
            for gB in range(len(rot[ai])):
                f1 = gap_face[ai][gB]
                if f1 not in cache_bfs:
                    cache_bfs[f1] = face_bfs(f1, forb)
                dmap = cache_bfs[f1]
                for gC in range(len(rot[aj])):
                    mat[gB][gC] = dmap.get(gap_face[aj][gC], 10 ** 9)
            pair_dist[(ai, aj)] = mat

    k = m + n
    if l == 2:
        best_tot = 10 ** 9
        best_info = None
        for gB0 in range(k):
            for gC0 in range(k):
                l0 = loc_table[0][gB0][gC0]
                if l0 >= best_tot:
                    continue
                for gB1 in range(k):
                    d10 = pair_dist[(1, 0)][gB1][gC0]
                    if l0 + d10 >= best_tot:
                        continue
                    for gC1 in range(k):
                        val = l0 + loc_table[1][gB1][gC1] + pair_dist[(0, 1)][gB0][gC1] + d10
                        if val < best_tot:
                            best_tot = val
                            best_info = (l0 + loc_table[1][gB1][gC1], val - l0 - loc_table[1][gB1][gC1])
        return cr, best_tot, best_info

    pairs_a = [[(gB, gC, loc_table[a][gB][gC]) for gB in range(k) for gC in range(k)] for a in range(3)]
    best_tot = 10 ** 9
    best_info = None
    for gB0, gC0, l0 in pairs_a[0]:
        if l0 >= best_tot:
            continue
        for gB1, gC1, l1 in pairs_a[1]:
            s01 = l0 + l1 + pair_dist[(0, 1)][gB0][gC1] + pair_dist[(1, 0)][gB1][gC0]
            if s01 >= best_tot:
                continue
            for gB2, gC2, l2 in pairs_a[2]:
                val = (
                    s01 + l2
                    + pair_dist[(0, 2)][gB0][gC2] + pair_dist[(2, 0)][gB2][gC0]
                    + pair_dist[(1, 2)][gB1][gC2] + pair_dist[(2, 1)][gB2][gC1]
                )
                if val < best_tot:
                    best_tot = val
                    best_info = (l0 + l1 + l2, val - (l0 + l1 + l2))
    return cr, best_tot, best_info


def verify_section3_phantom_routing_and_k1lmn():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 3 (BARRIER IX.3): l=3 PHANTOM-ROUTING FAILURE & K_{1^l,m,n} SINGLE-GRID SHORTFALL")
    print("=" * 88)

    # 3a. Exact phantom-routing identity H(l,m,n) == Z(m+l,n+l) - Phi(l,m,n) & K_{1,1,m,n} & K_{2k}-M / K_{2k}-e identities
    def Phi(l, m, n):
        return (
            z_fn(l) * z_fn(l)
            + z_fn(l) * (_floor_div(m * l, 2) + _floor_div(n * l, 2))
            + _floor_div(m * l, 2) * _floor_div(n * l, 2)
            - z_fn(l) * _floor_div(m * n, 2)
        )

    for l in range(1, 8):
        for m in range(1, 10):
            for n in range(1, 10):
                _check(H_tri(l, m, n) == Z_bip(m + l, n + l) - Phi(l, m, n), "Phi identity mismatch")
    for m in range(1, 15):
        for n in range(1, 15):
            _check(H_multi([1, 1, m, n]) - H_tri(2, m, n) == _floor_div(m, 2) * _floor_div(n, 2), "K_{1,1,m,n} diff mismatch")
    for k in range(2, 10):
        _check(H_multi([2] * k) == 6 * math.comb(k, 4), "H(2^k) == 6*C(k,4) [K_{2k}-M] mismatch")
        _check(H_multi([2] + [1] * (2 * k - 2)) == Z_kn(2 * k) - math.comb(k - 1, 2), "H(2,1^{2k-2}) == Z(2k)-C(k-1,2) [K_{2k}-e] mismatch")
    print("  [PASS] Algebraic identities verified: H(l,m,n)==Z(m+l,n+l)-Phi (l=1..7, m,n=1..9), H(1,1,m,n)-H(2,m,n)==floor(m/2)floor(n/2), H(2^k)=6*C(k,4) & H(2,1^{2k-2})=Z(2k)-C(k-1,2)!")

    # 3b. Exact-Q fixed-embedding gap/dual lower-bound model on optimal Harborth drawings
    #     (l=2 model-feasibility contrast vs l=3 obstruction exceeding both Phi and (Phi/H)*cr by +6!)
    for l, m, n, exp_H, exp_Phi, exp_extra in (
        (2, 3, 3, 7, 9, 8),
        (2, 3, 4, 12, 12, 12),
        (3, 3, 3, 15, 21, 27),
        (3, 3, 4, 25, 29, 35),
    ):
        pts = make_int_harborth_rect(l, m, n)
        cr, best_tot, info = _exact_phantom_routing_cost(pts, l, m, n)
        _check(cr == exp_H and best_tot == exp_extra and info[0] + info[1] == best_tot, "Routing mismatch on K_{%d,%d,%d}: cr=%d extra=%d info=%s" % (l, m, n, cr, best_tot, info))
        status = "<= Phi (gap/dual model-feasible)" if best_tot <= exp_Phi else "> Phi == (Phi/H)*cr (EXCEEDS BOTH CAPS BY +%d IN GAP/DUAL MODEL!)" % (best_tot - exp_Phi)
        print("  [PASS] Exact-Q Harborth K_{%d,%d,%d} (cr=%2d==H, Phi=%2d): gap/dual min_extra=%2d (loc=%2d, glob=%2d) %s" % (
            l, m, n, cr, exp_Phi, best_tot, info[0], info[1], status
        ))

    # 3c. Exact parity-wise bivariate polynomial shortfalls on K_{1^l, m, n} (l=1..4, ALL m, n >= 2):
    # Write m = 2a + pm, n = 2b + pn (a, b >= 1; pm, pn in {0, 1}). Both z_minus_dim and z_minus_H are
    # exact polynomials of degree <= 2 in (a, b) on each parity class (pm, pn), so verifying exact
    # agreement across the 5x5 grid (a, b) in {1..5}^2 algebraically proves the exact closed form
    # for ALL integers m, n >= 2:
    #   l = 1: ab - (1 - pn)a + 2*pm*b - pm*(1 - pn)             = (1/4)mn + O(m + n)
    #   l = 2: ab + 2b - 2 + pn                                  = (1/4)mn + O(m + n)
    #   l = 3: ab + 2*pn*a + 3*(1 + pm)*b - 2 + pm + 2*pn + 2*pm*pn = (1/4)mn + O(m + n)
    #   l = 4: (2 - pn)*a + (6 - pm)*b + pm + 3*pn - pm*pn       = linear Theta(m + n)
    #          (in particular: exact +4m for even balanced m=n=2a; exact +3m for odd balanced m=n=2a+1!)
    def _sf_exact(l, m, n):
        M, Np = m + l, n + l
        dx = _floor_div(M - 2, 2)
        dy = _floor_div(M - 3, 2)
        l1 = _floor_div(l, 2)
        l2 = _floor_div(l + 1, 2)
        z_minus_dim = (l1 * (dy + 1) + l2 * (dx + 1)) * (Np - 2) - 2 * l1 * l2
        z_minus_H = Z_bip(M, Np) - H_multi([1] * l + [m, n])
        return z_minus_dim - z_minus_H

    poly_sf = {
        1: lambda a, b, pm, pn: a * b - (1 - pn) * a + 2 * pm * b - pm * (1 - pn),
        2: lambda a, b, pm, pn: a * b + 2 * b - 2 + pn,
        3: lambda a, b, pm, pn: a * b + 2 * pn * a + 3 * (1 + pm) * b - 2 + pm + 2 * pn + 2 * pm * pn,
        4: lambda a, b, pm, pn: (2 - pn) * a + (6 - pm) * b + pm + 3 * pn - pm * pn,
    }
    for l in (1, 2, 3, 4):
        for pm in (0, 1):
            for pn in (0, 1):
                for a in range(1, 6):
                    for b in range(1, 6):
                        m, n = 2 * a + pm, 2 * b + pn
                        got = _sf_exact(l, m, n)
                        exp = poly_sf[l](a, b, pm, pn)
                        _check(got == exp, "Shortfall poly mismatch at l=%d, m=%d, n=%d: got %d != %d" % (l, m, n, got, exp))
    for l, exp_vals in ((1, (90, 380, 1560)), (2, (118, 438, 1678)), (3, (128, 458, 1718))):
        got_vals = tuple(_sf_exact(l, m, m) for m in (20, 40, 80))
        _check(got_vals == exp_vals, "Balanced even m=n shortfall mismatch at l=%d" % l)
        print("  [PASS] K_{1^%d, m, n} relaxed 0-offdiag shortfall: exact parity-wise poly == (1/4)mn+O(m+n) (all m,n>=2); even m=n=20,40,80: +%d/+%d/+%d!" % (
            l, got_vals[0], got_vals[1], got_vals[2]
        ))
    got_l4_even = tuple(_sf_exact(4, m, m) for m in (20, 40, 80))
    got_l4_odd = tuple(_sf_exact(4, m, m) for m in (21, 41, 81))
    _check(got_l4_even == (80, 160, 320) and got_l4_odd == (63, 123, 243), "l=4 balanced shortfall mismatch")
    print("  [PASS] K_{1^4, m, n} relaxed 0-offdiag shortfall: exact linear poly (2-pn)a+(6-pm)b+pm+3pn-pm*pn (all m,n>=2); even m=n: +4m (+80/+160/+320), odd m=n: +3m (+63/+123/+243)!")

    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("  [SECTION 3 PASSED in %d ms]\n" % dt_ms, flush=True)


# ===========================================================================
# SECTION 4: BARRIER IX.5 — CHAR-2 ARF (+0) & 3-FOLD DELETED-PRODUCT tau_D == 0
# ===========================================================================
GF16_PRIM = 0x1002D
GF16_ORDER = 65535
GF16_EXP = [0] * (2 * GF16_ORDER)
GF16_LOG = [0] * (GF16_ORDER + 1)
_x_gf = 1
for _i_gf in range(GF16_ORDER):
    GF16_EXP[_i_gf] = _x_gf
    GF16_EXP[_i_gf + GF16_ORDER] = _x_gf
    GF16_LOG[_x_gf] = _i_gf
    _x_gf <<= 1
    if _x_gf & 0x10000:
        _x_gf ^= GF16_PRIM


def _gf16_mul(a, b):
    if a == 0 or b == 0:
        return 0
    return GF16_EXP[GF16_LOG[a] + GF16_LOG[b]]


def _gf16_inv(a):
    if a == 0:
        _fail("GF(2^16) zero inverse")
    return GF16_EXP[GF16_ORDER - GF16_LOG[a]]


def _gf16_pow(a, e):
    if e == 0:
        return 1
    if a == 0:
        return 0
    return GF16_EXP[(GF16_LOG[a] * e) % GF16_ORDER]


def _gf16_trace(x):
    acc = 0
    cur = x
    for _ in range(16):
        acc ^= cur
        cur = _gf16_mul(cur, cur)
    _check(acc in (0, 1), "GF(2^16) trace not in F_2")
    return acc


def _lagrange_gf16(nodes):
    n = len(nodes)
    res = []
    for i in range(n):
        prod = 1
        xi = nodes[i]
        for j in range(n):
            if i != j:
                prod = _gf16_mul(prod, xi ^ nodes[j])
        res.append(_gf16_inv(prod))
    return res


def _gf16_rref(rows, ncols):
    M = [list(r) for r in rows]
    R = len(M)
    pivs = []
    rk = 0
    for c in range(ncols):
        piv = -1
        for r in range(rk, R):
            if M[r][c] != 0:
                piv = r
                break
        if piv == -1:
            continue
        if piv != rk:
            M[rk], M[piv] = M[piv], M[rk]
        inv = _gf16_inv(M[rk][c])
        row_rk = M[rk]
        for j in range(c, ncols):
            if row_rk[j]:
                row_rk[j] = _gf16_mul(row_rk[j], inv)
        for r in range(R):
            if r != rk and M[r][c] != 0:
                f = M[r][c]
                row_r = M[r]
                for j in range(c, ncols):
                    if row_rk[j]:
                        row_r[j] ^= _gf16_mul(f, row_rk[j])
        pivs.append((rk, c))
        rk += 1
    return rk, M, pivs


def _gf16_nullspace(rows, ncols):
    _, M, pivs = _gf16_rref(rows, ncols)
    pset = {c for _, c in pivs}
    free = [c for c in range(ncols) if c not in pset]
    basis = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for pr, pc in pivs:
            v[pc] = M[pr][fc]
        basis.append(v)
    return basis


def _build_S_basis_gf16(l, m, N, s_nodes, t_nodes):
    M, Np = m + l, N + l
    dx = _floor_div(M - 2, 2)
    du = _floor_div(Np - 2, 2)
    dy = _floor_div(M - 3, 2)
    dv = _floor_div(Np - 3, 2)
    mons = [(i, j, ip, jp) for i in range(dx + 1) for j in range(du + 1) for ip in range(dy + 1) for jp in range(dv + 1)]
    nmon = len(mons)
    midx = {mon: k for k, mon in enumerate(mons)}
    l1 = _floor_div(l, 2)
    A1 = list(range(l1))
    A2 = list(range(l1, l))
    cons = []
    for a in A1:
        sa, ta = s_nodes[a], t_nodes[a]
        for i in range(dx + 1):
            for jp in range(dv + 1):
                row = [0] * nmon
                for j in range(du + 1):
                    tj = _gf16_pow(ta, j)
                    for ip in range(dy + 1):
                        row[midx[(i, j, ip, jp)]] = _gf16_mul(tj, _gf16_pow(sa, ip))
                cons.append(row)
        for b in range(l):
            if b == a:
                continue
            tb = t_nodes[b]
            for i in range(dx + 1):
                for j in range(du + 1):
                    row = [0] * nmon
                    for ip in range(dy + 1):
                        sip = _gf16_pow(sa, ip)
                        for jp in range(dv + 1):
                            row[midx[(i, j, ip, jp)]] = _gf16_mul(sip, _gf16_pow(tb, jp))
                    cons.append(row)
    for a in A2:
        sa, ta = s_nodes[a], t_nodes[a]
        for j in range(du + 1):
            for ip in range(dy + 1):
                row = [0] * nmon
                for i in range(dx + 1):
                    si = _gf16_pow(sa, i)
                    for jp in range(dv + 1):
                        row[midx[(i, j, ip, jp)]] = _gf16_mul(si, _gf16_pow(ta, jp))
                cons.append(row)
        for b in range(l):
            if b == a:
                continue
            tb = t_nodes[b]
            for ip in range(dy + 1):
                for jp in range(dv + 1):
                    row = [0] * nmon
                    for i in range(dx + 1):
                        si = _gf16_pow(sa, i)
                        for j in range(du + 1):
                            row[midx[(i, j, ip, jp)]] = _gf16_mul(si, _gf16_pow(tb, j))
                    cons.append(row)
    return mons, _gf16_nullspace(cons, nmon)


def verify_section4_arf_and_tau():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 4 (BARRIER IX.5): CHAR-2 DEFECTIVE-RADICAL EMBEDDING (+0) & 3-FOLD tau_D == 0")
    print("=" * 88)

    # 4a. Exact q_D & Arf invariant on Path A (S + V_Hankel) over GF(2^16) for K_{3,3,3}, K_{3,3,4}, K_{3,4,4}
    for m, N, exp_H, exp_dimS, exp_dimV, exp_rad in (
        (3, 3, 15, 8, 4, 4),
        (3, 4, 25, 17, 6, 11),
        (4, 4, 40, 30, 8, 22),
    ):
        l = 3
        M, Np = m + l, N + l
        seen = set()
        uniq = []
        for k in range(M + Np + 20):
            _, rem = divmod(137 * k + 29, GF16_ORDER)
            v = GF16_EXP[rem]
            if v not in seen:
                seen.add(v)
                uniq.append(v)
        U_nodes = uniq[0:m]
        s_nodes = uniq[m:m + l]
        W_nodes = uniq[m + l:m + l + N]
        t_nodes = uniq[m + l + N:m + l + N + l]
        lam_Bp = _lagrange_gf16(U_nodes + s_nodes)
        lam_Cp = _lagrange_gf16(W_nodes + t_nodes)

        def edge_grid(e):
            et, u, v = e
            if et == "BC":
                return (U_nodes[u], W_nodes[v], _gf16_mul(lam_Bp[u], lam_Cp[v]))
            if et == "AC":
                return (s_nodes[u], W_nodes[v], _gf16_mul(lam_Bp[m + u], lam_Cp[v]))
            return (U_nodes[v], t_nodes[u], _gf16_mul(lam_Bp[v], lam_Cp[N + u]))

        mons, S_basis = _build_S_basis_gf16(l, m, N, s_nodes, t_nodes)
        _check(len(S_basis) == exp_dimS, "dim(S) mismatch on K_{3,%d,%d}" % (m, N))
        cA, cB, cC = make_oct6_S2(l, m, N)
        pts = {}
        for i, p in enumerate(cA):
            pts[("A", i)] = p
        for j, p in enumerate(cB):
            pts[("B", j)] = p
        for k, p in enumerate(cC):
            pts[("C", k)] = p
        edges = (
            [("BC", j, k) for j in range(m) for k in range(N)]
            + [("AC", i, k) for i in range(l) for k in range(N)]
            + [("AB", i, j) for i in range(l) for j in range(m)]
        )

        def endpoints(e):
            et, u, v = e
            if et == "BC":
                return ("B", u), ("C", v)
            if et == "AC":
                return ("A", u), ("C", v)
            return ("A", u), ("B", v)

        T_D = []
        unordered_pairs = []
        for i1 in range(len(edges)):
            e1 = edges[i1]
            u1, v1 = endpoints(e1)
            for i2 in range(i1 + 1, len(edges)):
                e2 = edges[i2]
                u2, v2 = endpoints(e2)
                if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                    continue
                if alg_cross_S2(pts[u1], pts[v1], pts[u2], pts[v2]) != 0:
                    unordered_pairs.append((len(T_D), len(T_D) + 1))
                    T_D.append((e1, e2))
                    T_D.append((e2, e1))
        _check(len(unordered_pairs) == exp_H, "cr != H on K_{3,%d,%d}" % (m, N))
        n_T = len(T_D)
        p2i = {pr: idx for idx, pr in enumerate(T_D)}
        swap_idx = [p2i[(f, e)] for (e, f) in T_D]
        weights_T = []
        coords_T = []
        mixA_idx = []
        for idx, (e, f) in enumerate(T_D):
            xe, we, le = edge_grid(e)
            xf, wf, lf = edge_grid(f)
            coords_T.append((xe, we, xf, wf))
            weights_T.append(_gf16_mul(_gf16_mul(le, lf), _gf16_mul(xe ^ xf, we ^ wf)))
            if (e[0] == "AB" and f[0] == "AC") or (e[0] == "AC" and f[0] == "AB"):
                mixA_idx.append(idx)

        ev_S = []
        for bvec in S_basis:
            row = [0] * n_T
            for idx, (xe, we, xf, wf) in enumerate(coords_T):
                acc = 0
                for mi, coeff in enumerate(bvec):
                    if coeff:
                        i0, j0, ip0, jp0 = mons[mi]
                        mv = _gf16_mul(_gf16_mul(_gf16_pow(xe, i0), _gf16_pow(we, j0)), _gf16_mul(_gf16_pow(xf, ip0), _gf16_pow(wf, jp0)))
                        acc ^= _gf16_mul(coeff, mv)
                row[idx] = acc
            ev_S.append(row)

        alpha_A = _lagrange_gf16(t_nodes)
        beta_B = _lagrange_gf16(U_nodes)
        gamma_C = _lagrange_gf16(W_nodes)
        dB = _floor_div(m, 2) - 1
        dC = _floor_div(N + 1, 2) - 1
        dBp = _floor_div(m + 1, 2) - 1
        dCp = _floor_div(N, 2) - 1
        V_all = []
        for i in range(dB + 1):
            for j in range(dC + 1):
                row = [0] * n_T
                for idx in mixA_idx:
                    e, f = T_D[idx]
                    if e[0] == "AB" and f[0] == "AC":
                        a1, b, a2, c = e[1], e[2], f[1], f[2]
                        g3 = _gf16_mul(_gf16_mul(alpha_A[a1], beta_B[b]), _gf16_mul(_gf16_mul(alpha_A[a2], gamma_C[c]), t_nodes[a1] ^ t_nodes[a2]))
                        sc = _gf16_mul(g3, _gf16_inv(weights_T[idx]))
                        row[idx] = _gf16_mul(sc, _gf16_mul(_gf16_pow(U_nodes[b], i), _gf16_pow(W_nodes[c], j)))
                V_all.append(row)
        for k_i in range(dBp + 1):
            for l_i in range(dCp + 1):
                row = [0] * n_T
                for idx in mixA_idx:
                    e, f = T_D[idx]
                    if e[0] == "AC" and f[0] == "AB":
                        b, c = f[2], e[2]
                        row[idx] = _gf16_mul(_gf16_pow(U_nodes[b], k_i), _gf16_pow(W_nodes[c], l_i))
                V_all.append(row)
        _check(len(V_all) == exp_dimV, "dim(V_H) mismatch")

        def omega(u, v):
            acc = 0
            for idx in range(n_T):
                if u[idx] and v[swap_idx[idx]]:
                    acc ^= _gf16_mul(weights_T[idx], _gf16_mul(u[idx], v[swap_idx[idx]]))
            return acc

        def qval(u):
            acc = 0
            for i_f, i_r in unordered_pairs:
                if u[i_f] and u[i_r]:
                    acc ^= _gf16_mul(weights_T[i_f], _gf16_mul(u[i_f], u[i_r]))
            return acc

        # Verify V_Hankel is TOTALLY q_D-SINGULAR (q_D == 0 and Omega_D == 0 on V_H)
        _check(all(qval(v) == 0 for v in V_all), "V_Hankel not q_D-singular")
        _check(all(omega(u, v) == 0 for u in V_all for v in V_all), "V_Hankel not Omega-isotropic")

        comb = ev_S + V_all
        dimC = len(comb)
        rk_ev_comb, _, _ = _gf16_rref(comb, n_T)
        _check(rk_ev_comb == dimC, "E_D(S+V_H) not injective: rk=%d != %d" % (rk_ev_comb, dimC))
        G = [[omega(comb[i], comb[j]) for j in range(dimC)] for i in range(dimC)]
        rk_G, _, _ = _gf16_rref(G, dimC)
        rad_coords = _gf16_nullspace(G, dimC)
        _check(rk_G == 2 * exp_dimV and len(rad_coords) == exp_rad, "Path A rank/radical mismatch")
        rad_vecs = []
        nz_rad_q = 0
        for cvec in rad_coords:
            w = [0] * n_T
            for i, coeff in enumerate(cvec):
                if coeff:
                    for idx in range(n_T):
                        w[idx] ^= _gf16_mul(coeff, comb[i][idx])
            rad_vecs.append(w)
            if qval(w) != 0:
                nz_rad_q += 1
        _check(nz_rad_q == exp_rad, "Expected q_D|_R != 0 on all radical basis vecs")

        # Exact square root in perfect field GF(2^16): sqrt(x) = x^(2^15) = x^32768
        def gf16_sqrt(x):
            return _gf16_pow(x, 32768)

        # Build explicit basis of R_0 = ker(q_D|_R) (codimension 1 in R) and pivot r_1 in R \ R_0
        r1 = rad_vecs[0]
        qr1 = qval(r1)
        _check(qr1 != 0, "Expected q_D(r1) != 0")
        sr1 = gf16_sqrt(qr1)
        _check(_gf16_mul(sr1, sr1) == qr1, "GF(2^16) sqrt check failed")
        inv_sr1 = _gf16_inv(sr1)
        R0_vecs = []
        for rv in rad_vecs[1:]:
            qrv = qval(rv)
            sc = _gf16_mul(gf16_sqrt(qrv), inv_sr1)
            r0v = [rv[t] ^ _gf16_mul(sc, r1[t]) for t in range(n_T)]
            _check(qval(r0v) == 0, "Constructed R_0 vector not q_D-singular")
            R0_vecs.append(r0v)
        _check(len(R0_vecs) == exp_rad - 1, "dim(R_0) != dim(R) - 1")

        # Symplectic Gram-Schmidt extracts ONE nondegenerate complement W_0 with symplectic basis (e_k, f_k)
        pool = [list(v) for v in comb]
        symp_pairs = []
        arf_elem0 = 0
        while True:
            found = None
            for i in range(len(pool)):
                for j in range(i + 1, len(pool)):
                    val = omega(pool[i], pool[j])
                    if val != 0:
                        found = (i, j, val)
                        break
                if found is not None:
                    break
            if found is None:
                break
            i, j, val = found
            e = pool[i]
            inv_v = _gf16_inv(val)
            f = [_gf16_mul(inv_v, x) for x in pool[j]]
            symp_pairs.append((e, f))
            arf_elem0 ^= _gf16_mul(qval(e), qval(f))
            new_pool = []
            for k_i, w in enumerate(pool):
                if k_i == i or k_i == j:
                    continue
                wf, we = omega(w, f), omega(w, e)
                new_pool.append([w[t] ^ _gf16_mul(wf, e[t]) ^ _gf16_mul(we, f[t]) for t in range(n_T)])
            pool = new_pool
        _check(2 * len(symp_pairs) == rk_G, "Symplectic pair count mismatch")
        arf_W0 = _gf16_trace(arf_elem0)
        _check(arf_W0 == 0, "Expected selected complement Arf(W_0) == 0")

        # Construct alternative complement W_1 by shifting first pair (e_0, f_0) by r_1 in R \ R_0 to flip Arf -> 1!
        # Proves constructively that q_D does NOT descend to (S+V_H)/R and no intrinsic quotient Arf exists!
        e0, f0 = symp_pairs[0]
        f0_alt = f0
        if qval(f0_alt) == 0:
            f0_alt = [f0[t] ^ r1[t] for t in range(n_T)]
        qf0_alt = qval(f0_alt)
        _check(qf0_alt != 0, "Shifted f0_alt has zero qval")
        # Pick alpha in GF(2^16) with Tr(alpha) == 1 (2048 has trace 1)
        tr1_elem = 2048
        _check(_gf16_trace(tr1_elem) == 1, "Trace-1 element check failed")
        # Want Tr(q(e0 + lam*r1)*q(f0_alt) + q(e0)*q(f0)) == 1
        cur_delta = _gf16_mul(qval(e0), qf0_alt) ^ _gf16_mul(qval(e0), qval(f0))
        need = tr1_elem if _gf16_trace(cur_delta) == 0 else 0
        lam_sq = _gf16_mul(need, _gf16_inv(_gf16_mul(qr1, qf0_alt)))
        lam_sh = gf16_sqrt(lam_sq)
        e0_alt = [e0[t] ^ _gf16_mul(lam_sh, r1[t]) for t in range(n_T)]
        _check(omega(e0_alt, f0_alt) == 1, "Shifted pair omega != 1")
        arf_elem1 = arf_elem0 ^ _gf16_mul(qval(e0), qval(f0)) ^ _gf16_mul(qval(e0_alt), qval(f0_alt))
        arf_W1 = _gf16_trace(arf_elem1)
        _check(arf_W1 == 1, "Expected radical-shifted complement Arf(W_1) == 1")

        # Constructive Isometric Embedding Theorem: build explicit isometry Phi: (E_D(S+V_H), q_D) -> (H^{2c}, q_hyp)
        # with exact c = r + dim(R) (= dim(S) = symplectic Witt bound), proving literal +0 quadratic-refinement gain!
        # First shift every symplectic basis vector of W_0 by multiples of r_1 so all pairs (e'_k, f'_k) are split
        # hyperbolic (q(e'_k) == 0, q(f'_k) == 0, omega(e'_k, f'_k) == 1) — wait: shifting e'_k = e_k + sqrt(q(e_k)/qr1)*r1
        # makes q(e'_k) == 0; then f''_k = f'_k + q(f'_k)*e'_k has q(f''_k) == 0 and omega(e'_k, f''_k) == 1!
        hyp_basis = []
        for e_k, f_k in symp_pairs:
            sc_e = _gf16_mul(gf16_sqrt(qval(e_k)), inv_sr1)
            e_p = [e_k[t] ^ _gf16_mul(sc_e, r1[t]) for t in range(n_T)]
            _check(qval(e_p) == 0, "Hyperbolic e_p not singular")
            qfk = qval(f_k)
            f_p = [f_k[t] ^ _gf16_mul(qfk, e_p[t]) for t in range(n_T)]
            _check(qval(f_p) == 0 and omega(e_p, f_p) == 1, "Hyperbolic pair check failed")
            hyp_basis.append((e_p, f_p))

        # Assemble full basis B = [e'_0, f'_0, ..., e'_{r-1}, f'_{r-1}, R0_0, ..., R0_{d_R-2}, r_1] of E_D(S+V_H)
        full_B = []
        for e_p, f_p in hyp_basis:
            full_B.append(e_p)
            full_B.append(f_p)
        full_B.extend(R0_vecs)
        full_B.append(r1)
        _check(len(full_B) == dimC, "Assembled basis size mismatch")
        rk_B, _, _ = _gf16_rref(full_B, n_T)
        _check(rk_B == dimC, "Assembled basis not full rank")

        # Target hyperbolic space H^{2c} with c = r + dim(R), coords (x_0, y_0, ..., x_{c-1}, y_{c-1}),
        # q_hyp(z) = sum_{p=0}^{c-1} x_p * y_p, Omega_hyp(z, w) = sum_{p=0}^{c-1} (x_p w_y_p + y_p w_x_p).
        c_hyp = exp_dimV + exp_rad
        phi_B = []
        for k_i in range(exp_dimV):
            ve = [0] * (2 * c_hyp)
            ve[2 * k_i] = 1
            vf = [0] * (2 * c_hyp)
            vf[2 * k_i + 1] = 1
            phi_B.append(ve)
            phi_B.append(vf)
        for j_i in range(exp_rad - 1):
            v0 = [0] * (2 * c_hyp)
            v0[2 * (exp_dimV + j_i)] = 1
            phi_B.append(v0)
        vr1 = [0] * (2 * c_hyp)
        vr1[2 * (c_hyp - 1)] = sr1
        vr1[2 * (c_hyp - 1) + 1] = sr1
        phi_B.append(vr1)

        def q_hyp(z):
            acc = 0
            for p_i in range(c_hyp):
                acc ^= _gf16_mul(z[2 * p_i], z[2 * p_i + 1])
            return acc

        def om_hyp(z, w):
            acc = 0
            for p_i in range(c_hyp):
                acc ^= _gf16_mul(z[2 * p_i], w[2 * p_i + 1]) ^ _gf16_mul(z[2 * p_i + 1], w[2 * p_i])
            return acc

        for i_b in range(dimC):
            _check(q_hyp(phi_B[i_b]) == qval(full_B[i_b]), "Isometry q_hyp mismatch at %d" % i_b)
            for j_b in range(i_b + 1, dimC):
                _check(om_hyp(phi_B[i_b], phi_B[j_b]) == omega(full_B[i_b], full_B[j_b]), "Isometry Omega mismatch at (%d,%d)" % (i_b, j_b))

        print("  [PASS] Path A S+V_H K_{3,%d,%d} (cr=%2d): rk(E_D)=%2d, rk(Omega)=%2d (2r=%2d), dim(R)=%2d, dim(R_0)=%2d, q_D|_{V_H}==0, q_D|_R!=0 (%d/%d);" % (
            m, N, exp_H, rk_ev_comb, rk_G, 2 * exp_dimV, exp_rad, exp_rad - 1, nz_rad_q, exp_rad
        ))
        print("         No quotient Arf (complements realize Arf=0 & Arf=1); EXPLICIT isometry (S+V_H, q_D) -> H^{2*%d} certified (+0 gain over Witt)!" % c_hyp)

    # 4a-bis. Direct GF(2^16) verification of q_D|_{B_9^{mix}(1,1,1)} == 0 & Omega_D|_{B_9^{mix}} == 0
    #         on BOTH Harborth Oct(6) K_{3,3,3} (pure=3, mix=12) AND 3-ray K_{3,3,3} (pure=27, mix=0)!
    of333 = [0, 0, 0, 1, 1, 1, 2, 2, 2]
    edges333_b9 = [(u, v) for u in range(9) for v in range(u + 1, 9) if of333[u] != of333[v]]
    plane_rays_b9 = ((1, 0), (-1, 2), (-1, -2))
    perps_b9 = ((0, 1), (-2, -1), (2, -1))
    pts_3ray_b9 = []
    for c in range(3):
        rx, ry = plane_rays_b9[c]
        px, py = perps_b9[c]
        for k in range(3):
            r = (k + 1) * 1000000
            bend = k * k * 13 + c * 7 + 5
            pts_3ray_b9.append((r * rx + bend * px, r * ry + bend * py, 100000000))
    cA_b9, cB_b9, cC_b9 = make_oct6_S2(3, 3, 3)
    pts_oct_b9 = list(cA_b9) + list(cB_b9) + list(cC_b9)

    # Distinct GF(2^16) nodes for A, B, C Lagrange weights on B_9(1,1,1) (d_t=d_x=d_u=0)
    tn_b9 = [GF16_EXP[11], GF16_EXP[23], GF16_EXP[37]]
    xn_b9 = [GF16_EXP[53], GF16_EXP[71], GF16_EXP[89]]
    un_b9 = [GF16_EXP[101], GF16_EXP[113], GF16_EXP[131]]
    wt_b9 = _lagrange_gf16(tn_b9)
    wx_b9 = _lagrange_gf16(xn_b9)
    wu_b9 = _lagrange_gf16(un_b9)
    e_meta_b9 = []
    for u, v in edges333_b9:
        c1, c2 = of333[u], of333[v]
        if c1 == 0 and c2 == 1:
            e_meta_b9.append(("AB", _gf16_mul(wt_b9[u], wx_b9[v - 3])))
        elif c1 == 0 and c2 == 2:
            e_meta_b9.append(("AC", _gf16_mul(wt_b9[u], wu_b9[v - 6])))
        else:
            e_meta_b9.append(("BC", _gf16_mul(wx_b9[u - 3], wu_b9[v - 6])))
    mix_blocks_b9 = (("AB", "AC"), ("AC", "AB"), ("AB", "BC"), ("BC", "AB"), ("AC", "BC"), ("BC", "AC"))

    for dname, dpts, exp_pure, exp_mix in (
        ("Harborth_Oct6", pts_oct_b9, 3, 12),
        ("3-ray_M0", pts_3ray_b9, 27, 0),
    ):
        pure_c, mix_c = 0, 0
        T_b9 = []
        unord_b9 = []
        for i in range(len(edges333_b9)):
            u1, v1 = edges333_b9[i]
            t1, l1 = e_meta_b9[i]
            for j in range(i + 1, len(edges333_b9)):
                u2, v2 = edges333_b9[j]
                if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                    continue
                if alg_cross_S2(dpts[u1], dpts[v1], dpts[u2], dpts[v2]) != 0:
                    t2, l2 = e_meta_b9[j]
                    if t1 == t2:
                        pure_c += 1
                    else:
                        mix_c += 1
                    w_ef = _gf16_mul(l1, l2)
                    unord_b9.append((len(T_b9), len(T_b9) + 1, w_ef))
                    T_b9.append((t1, t2, w_ef))
                    T_b9.append((t2, t1, w_ef))
        _check(pure_c == exp_pure and mix_c == exp_mix, "%s K_{3,3,3} sector mismatch: pure=%d mix=%d" % (dname, pure_c, mix_c))
        basis_mix = [[1 if (t1, t2) == blk else 0 for (t1, t2, _) in T_b9] for blk in mix_blocks_b9]
        for bi in range(6):
            qv = 0
            for i_f, i_r, w_ef in unord_b9:
                if basis_mix[bi][i_f] and basis_mix[bi][i_r]:
                    qv ^= w_ef
            _check(qv == 0, "B_9^{mix} q_D(b_%d) != 0 on %s" % (bi, dname))
            for bj in range(6):
                ov = 0
                for i_f, i_r, w_ef in unord_b9:
                    if (basis_mix[bi][i_f] and basis_mix[bj][i_r]) ^ (basis_mix[bi][i_r] and basis_mix[bj][i_f]):
                        ov ^= w_ef
                _check(ov == 0, "B_9^{mix} Omega_D(b_%d,b_%d) != 0 on %s" % (bi, bj, dname))
    print("  [PASS] Direct GF(2^16) B_9^{mix}(1,1,1) check on Harborth_Oct6 (pure=3, mix=12) & 3-ray (pure=27, mix=0): q_D(b_i)==0 (6/6) & Omega_D(b_i,b_j)==0 (36/36)!")

    # 4b. 3-Fold Deleted Product tau_D on S^2: p_inf-invariance + Harborth Oct(6) vanishing + exact-Q R-III jump rank 36/36!
    def wind_S2(pts, cyc, p, p_inf):
        k = len(cyc)
        wt = 0
        for idx in range(k):
            s, _ = signed_cross_S2_pt(p, p_inf, pts[cyc[idx]], pts[cyc[(idx + 1) % k]])
            wt += s
        return wt

    def tau_triple(pts, C1, C2, C3, p_inf):
        tot = 0
        for i in range(3):
            a, b = pts[C1[i]], pts[C1[(i + 1) % 3]]
            for j in range(3):
                c, d = pts[C2[j]], pts[C2[(j + 1) % 3]]
                s, w = signed_cross_S2_pt(a, b, c, d)
                if s != 0:
                    tot += s * wind_S2(pts, C3, w, p_inf)
        return tot

    # 3-ray M=0 drawing of K_{3,3,3} (cr=27): tau != 0 on 8/36 and p_inf-independent across 5 distinct p_inf!
    plane_rays = ((1, 0), (-1, 2), (-1, -2))
    perps = ((0, 1), (-2, -1), (2, -1))
    pts_3ray = []
    for c in range(3):
        rx, ry = plane_rays[c]
        px, py = perps[c]
        for k in range(3):
            r = (k + 1) * 1000000
            bend = k * k * 13 + c * 7 + 5
            pts_3ray.append((r * rx + bend * px, r * ry + bend * py, 100000000))
    tri_parts = [((0, pB[0], pC[0]), (1, pB[1], pC[1]), (2, pB[2], pC[2]))
                 for pB in itertools.permutations((3, 4, 5)) for pC in itertools.permutations((6, 7, 8))]
    p_infs = (
        (1000003, 2000009, 3000017),
        (-2000003, 1000007, 5000011),
        (7000001, -3000013, -1000009),
        (-1000001, -9000011, 2000023),
        (3000019, 1000033, -8000009),
    )
    ref_3ray = [tau_triple(pts_3ray, C1, C2, C3, p_infs[0]) for C1, C2, C3 in tri_parts]
    nz_3ray = sum(1 for v in ref_3ray if v != 0)
    _check(nz_3ray == 8, "3-ray tau nz=%d != 8" % nz_3ray)
    for pinf in p_infs[1:]:
        _check([tau_triple(pts_3ray, C1, C2, C3, pinf) for C1, C2, C3 in tri_parts] == ref_3ray, "tau_D depended on p_inf!")
    print("  [PASS] 3-fold deleted-product tau_D: exact S^2 p_inf-independence verified across 5 p_inf on 3-ray K_{3,3,3} (nz=8/36)!")

    # Harborth Oct(6) vanishing on K_{3,3,3} (0/36), K_{3,3,4} (0/144), K_{4,4,4} (0/2304)
    for l, m, N, exp_tot in ((3, 3, 3, 36), (3, 3, 4, 144), (4, 4, 4, 2304)):
        cA, cB, cC = make_oct6_S2(l, m, N)
        pts_h = list(cA) + list(cB) + list(cC)
        A, B, C = list(range(l)), list(range(l, l + m)), list(range(l + m, l + m + N))
        tot_t = 0
        nz_t = 0
        for a3 in itertools.combinations(A, 3):
            for b3 in itertools.combinations(B, 3):
                for c3 in itertools.combinations(C, 3):
                    for pB in itertools.permutations(b3):
                        for pC in itertools.permutations(c3):
                            tot_t += 1
                            if tau_triple(pts_h, (a3[0], pB[0], pC[0]), (a3[1], pB[1], pC[1]), (a3[2], pB[2], pC[2]), p_infs[0]) != 0:
                                nz_t += 1
        _check(tot_t == exp_tot and nz_t == 0, "Harborth Oct(6) K_{%d,%d,%d} tau != 0: %d/%d" % (l, m, N, nz_t, tot_t))
        print("  [PASS] Harborth Oct(6) K_{%d,%d,%d}: tau_D == 0 identically across ALL %d/%d disjoint rainbow 3-triangle triples!" % (l, m, N, tot_t, tot_t))

    # Exact-Q R-III jump rank == 36 / 36 on K_{3,3,3}
    of333 = [0, 0, 0, 1, 1, 1, 2, 2, 2]
    edges333 = [(u, v) for u in range(9) for v in range(u + 1, 9) if of333[u] != of333[v]]
    e_idx = {e: i for i, e in enumerate(edges333)}
    tri_edges = []
    for C1, C2, C3 in tri_parts:
        sets = []
        for cyc in (C1, C2, C3):
            es = {}
            for idx in range(3):
                u, v = cyc[idx], cyc[(idx + 1) % 3]
                if u < v:
                    es[e_idx[(u, v)]] = 1
                else:
                    es[e_idx[(v, u)]] = -1
            sets.append(es)
        tri_edges.append(sets)

    jump_rows_int = []
    for i in range(27):
        s1 = set(edges333[i])
        for j in range(i + 1, 27):
            u2, v2 = edges333[j]
            if u2 in s1 or v2 in s1:
                continue
            s12 = s1 | {u2, v2}
            for k in range(j + 1, 27):
                u3, v3 = edges333[k]
                if u3 in s12 or v3 in s12:
                    continue
                row = [0] * 36
                nz = False
                for tidx, (es1, es2, es3) in enumerate(tri_edges):
                    val = 0
                    for (a, b, c), sgn in (
                        ((i, j, k), 1), ((j, k, i), 1), ((k, i, j), 1),
                        ((j, i, k), -1), ((i, k, j), -1), ((k, j, i), -1),
                    ):
                        if a in es1 and b in es2 and c in es3:
                            val += sgn * es1[a] * es2[b] * es3[c]
                    if val != 0:
                        row[tidx] = val
                        nz = True
                if nz:
                    jump_rows_int.append(row)
    _check(len(jump_rows_int) == 558, "Expected 558 nonzero R-III jumps, got %d" % len(jump_rows_int))
    # Select 36 independent pivot rows mod 10^9+7, then verify exact-Q rank 36/36 on those 36 integer rows!
    MOD = 1000000007
    piv_mod = {}
    chosen_idx = []
    for ridx, r in enumerate(jump_rows_int):
        x = [v % MOD for v in r]
        for c in range(36):
            v = x[c]
            if v == 0:
                continue
            p = piv_mod.get(c)
            if p is not None:
                for cc in range(c, 36):
                    x[cc] = (x[cc] - v * p[cc]) % MOD
            else:
                inv = pow(v, MOD - 2, MOD)
                piv_mod[c] = [(val * inv) % MOD for val in x]
                chosen_idx.append(ridx)
                break
    _check(len(chosen_idx) == 36, "Mod-p R-III jump rank != 36")
    # 100% exact-Q rank check on the 36 chosen integer rows (zero mod-p trust needed!)
    sub36 = [[Fraction(v) for v in jump_rows_int[ridx]] for ridx in chosen_idx]
    rk_r3 = 0
    for c in range(36):
        piv = -1
        for r in range(rk_r3, 36):
            if sub36[r][c] != 0:
                piv = r
                break
        _check(piv != -1, "Exact-Q R-III 36x36 submatrix rank deficient at col %d" % c)
        if piv != rk_r3:
            sub36[rk_r3], sub36[piv] = sub36[piv], sub36[rk_r3]
        inv = _fdiv(Fraction(1), sub36[rk_r3][c])
        row_rk = sub36[rk_r3]
        for j in range(c, 36):
            row_rk[j] *= inv
        for r in range(rk_r3 + 1, 36):
            if sub36[r][c] != 0:
                f = sub36[r][c]
                row_r = sub36[r]
                for j in range(c, 36):
                    row_r[j] -= f * row_rk[j]
        rk_r3 += 1
    _check(rk_r3 == 36, "Exact-Q R-III rank != 36")
    print("  [PASS] Exact-Q R-III jump rank on K_{3,3,3} (558 nonzero 3K_2 jumps): full rank 36/36 => 0/36 fixed R-III-invariant linear tau_D functionals!")

    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("  [SECTION 4 PASSED in %d ms]\n" % dt_ms, flush=True)


# ===========================================================================
# SECTION 5: BARRIER IX.6 — FELSNER-TYPE STRAIGHT-LINE ANTIPODAL-FREE OBSTRUCTIONS
# ===========================================================================
WITNESS_K333_CPF_R2 = (
    ((10999, 14758), (-1516, 785), (8981, -15274)),
    ((4592, 5960), (4483, -9112), (-18505, -3098)),
    ((5203, -2339), (-12134, -968), (13181, 21228)),
)

WITNESS_K334_CPF_R2 = (
    ((26116, -6607), (3122, -2424), (2765, -9112)),
    ((-1622, 1196), (8479, -4193), (-6727, 6046)),
    ((3040, -5374), (11857, -4554), (-2614, 2426), (8928, -25333)),
)


def _antipodal_audit_2d(parts_pts):
    sizes = tuple(len(p) for p in parts_pts)
    l, m, n = sizes
    pts = [pt for p in parts_pts for pt in p]
    of = [0] * l + [1] * m + [2] * n
    V = l + m + n
    edges = [(u, v) for u in range(V) for v in range(u + 1, V) if of[u] != of[v]]
    cp = check_general_position_2d(pts, edges)
    cr = len(cp)
    # Count pairwise star crossings c_{uv} for every same-part pair
    pair_c = {}
    for ei, ej in cp:
        u1, v1 = edges[ei]
        u2, v2 = edges[ej]
        by_p = [[], [], []]
        for v in (u1, v1, u2, v2):
            by_p[of[v]].append(v)
        for p in range(3):
            if len(by_p[p]) == 2:
                a, b = sorted(by_p[p])
                pair_c[(p, a, b)] = pair_c.get((p, a, b), 0) + 1
    part_lists = (list(range(0, l)), list(range(l, l + m)), list(range(l + m, V)))
    clean = []
    min_c = []
    for p in range(3):
        vals = [pair_c.get((p, u, v), 0) for u, v in itertools.combinations(part_lists[p], 2)]
        clean.append(sum(1 for x in vals if x == 0))
        min_c.append(min(vals) if vals else 0)

    # Dynamic antipodal shelling check (can peel clean pairs across any part until H==0?)
    alive = [set(part_lists[p]) for p in range(3)]
    steps = 0
    while True:
        cur_sz = tuple(len(s) for s in alive)
        if H_tri(*cur_sz) == 0:
            return cr, clean, min_c, True, steps, cur_sz
        # Recompute active clean pair on remaining vertices
        found_pair = None
        for p in range(3):
            act_p = sorted(alive[p])
            for u, v in itertools.combinations(act_p, 2):
                # Check if any active crossing uses both u and v
                c_uv = 0
                for ei, ej in cp:
                    u1, v1 = edges[ei]
                    u2, v2 = edges[ej]
                    if all(x in alive[of[x]] for x in (u1, v1, u2, v2)):
                        if u in (u1, v1, u2, v2) and v in (u1, v1, u2, v2):
                            c_uv += 1
                            break
                if c_uv == 0:
                    found_pair = (p, u, v)
                    break
            if found_pair is not None:
                break
        if found_pair is None:
            return cr, clean, min_c, False, steps, cur_sz
        p, u, v = found_pair
        alive[p].remove(u)
        alive[p].remove(v)
        steps += 1


def verify_section5_felsner_obstructions():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 5 (BARRIER IX.6): FELSNER-TYPE STRAIGHT-LINE ANTIPODAL-FREE OBSTRUCTIONS (#158)")
    print("=" * 88)

    for name, wit, exp_H, exp_edges, exp_minc in (
        ("WITNESS_K333_CPF_R2", WITNESS_K333_CPF_R2, 15, 27, [1, 1, 1]),
        ("WITNESS_K334_CPF_R2", WITNESS_K334_CPF_R2, 25, 33, [2, 1, 1]),
    ):
        cr, clean, min_c, shellable, _, _ = _antipodal_audit_2d(wit)
        sizes = tuple(len(p) for p in wit)
        n_edges = sizes[0] * sizes[1] + sizes[0] * sizes[2] + sizes[1] * sizes[2]
        _check(cr == exp_H and n_edges == exp_edges and clean == [0, 0, 0] and min_c == exp_minc and not shellable,
               "%s audit failed: cr=%d clean=%s min_c=%s shellable=%s" % (name, cr, clean, min_c, shellable))
        print("  [PASS] %-20s | K_{%d,%d,%d} (%2d verts, %2d edges) | cr==%2d==H | 0 collinear, 0 triple cr | clean=%s | min_c=%s | shellable=False" % (
            name, sizes[0], sizes[1], sizes[2], sum(sizes), n_edges, cr, clean, min_c
        ))

    # Positive contrast: Harborth_6ray K_{3,3,3} & K_{3,3,4} ARE dynamically antipodally shellable!
    for l, m, n in ((3, 3, 3), (3, 3, 4)):
        pts = make_int_harborth_rect(l, m, n)
        parts_pts = (tuple(pts[0:l]), tuple(pts[l:l + m]), tuple(pts[l + m:l + m + n]))
        cr, _, _, shellable, steps, base_sz = _antipodal_audit_2d(parts_pts)
        _check(cr == H_tri(l, m, n) and shellable, "Harborth_6ray K_{%d,%d,%d} should be shellable" % (l, m, n))
        print("  [PASS] Positive contrast Harborth_6ray K_{%d,%d,%d} | cr==%2d==H | dynamically shelled in %d steps -> planar base %s (H=0)" % (
            l, m, n, cr, steps, base_sz
        ))

    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("  [SECTION 5 PASSED in %d ms]\n" % dt_ms, flush=True)


def main():
    t0 = time.monotonic_ns()
    verify_section1_real_sdp_barrier()
    verify_section2_jrc_falsification()
    verify_section3_phantom_routing_and_k1lmn()
    verify_section4_arf_and_tau()
    verify_section5_felsner_obstructions()
    dt_ms = _floor_div(time.monotonic_ns() - t0, 1000000)
    print("=" * 88)
    print("ALL 5 CATEGORY IX BARRIER SECTIONS PASSED 100%% (in %d ms)!" % dt_ms)
    print("=" * 88)


if __name__ == "__main__":
    main()
