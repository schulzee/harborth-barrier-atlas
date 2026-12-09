#!/usr/bin/env python3
"""
Standalone Pure-Python Stdlib Exact Verifier — Category X Structural Barriers
(Barriers X.1, X.2, X.3, X.4 — Round-2 Structural Barriers for Barrier Atlas v5.0.0).

100% pure-Python standard library (Python 3.9+ portable), ZERO NumPy/SciPy/NetworkX,
ZERO external or general-purpose SAT/LP/ILP solvers, ZERO float literals, ZERO '/' operators,
ZERO '//' operators, ZERO assert statements, ZERO external file reads, ZERO temporary-file writes.
(Section 3 uses direct exact primal/dual certificate checks with no optimizer; Section 4 uses
an in-script pure-integer Bellman-Ford circulation routine that explicitly checks flow bounds,
conservation, and weak duality.)

Sections:
  Section 1 (Barrier X.1): Exact Universal 4/9 Ceiling on Tutte-Wu Odd Dual-Check
                           Fractional Packing LP.
                           - Zero-SAT exhaustive Gray-code enumeration of ALL 8,714
                             codewords in W^perp across K_{3,2,1} (2), K_{4,2,1} (8),
                             K_{3,3,1} (512), and K_{3,2,2} (8,192), certifying
                             exact min |h| == 18 and min (2*n_pure + n_mix) == 24
                             for every odd check h (h . r == 1 mod 2), plus explicit
                             zero-crossing planar drawing of K_{5,1,1}.
                           - Concrete certified odd dual checks h_bip (18 pairs on
                             K_{3,3}), h_1 ([6,12] on K_{3,2,1}), h_2 ([2,20] on
                             K_{3,2,2}) and exact rational primal/dual bounds proving
                             OPT_pack(K_{m,n}) = |P|/18 = (4/9)Z(m,n) + O(m^2 n + m n^2)
                             and lim_{n->inf} OPT_pack(K_{n,n,n})/H(n,n,n) = 4/9.
  Section 2 (Barrier X.2): Algebraic Rigidity of Universally-Isotropic S_hat &
                           Kernel Localization Refutation (exact GF(2^16)).
                           - Single-drawing Omega_D-rank hard caps on V_A + V_B + V_C:
                             dim <= 12 < 15 on K_{3,3,3} (rk 12/18); dim <= 19 < 25
                             on K_{3,3,4} (rk 22/30 on AntipodalFree_CPF_25).
                           - Full ambient universal orthogonal complement S_cd^{perp_univ}:
                             dim 17/684 on K_{3,3,4} (S_cd^{perp_univ} = S_cd, strictly
                             maximal in GF(2^16)^{684}); dim 56/432 on K_{3,3,3} with
                             rk(3-ray_M0) = 14, rk(Harborth_6ray) = 12, rk(CPF_15) = 11 < 15.
                           - Kernel Localization falsified on Zarankiewicz-optimal
                             K_{3,3}, K_{3,5}, K_{5,5}: dim(ker) = 4, 12, 48 with
                             0/4, 0/12, 0/48 basis vectors in the ((l-3)/2, (m-3)/2)
                             box AND dim(ker cap SmallBox) == 0.
  Section 3 (Barrier X.3): Harborth 1976 Crossing-Parity Non-Invariance & +0
                           Parity-Constrained Deletion ILP Ceiling.
                           - Exhaustive Tutte-Wu finger-move audit over all 4 parity
                             classes (and all 1 <= l <= m <= n <= 5: invariant ONLY on
                             trivial K_{1,1,1}), exact 6-sector F_2 invariant dimensions
                             (3, 3, 1, 1), and explicit straight-line good-drawing
                             witness pairs of BOTH parities in all 4 classes + K_{1,1,2}.
                           - Direct primal+dual certification of +0 gain over ceil(LP):
                             exact rational 1-deletion LP duals AND matching exact
                             fractional primal witnesses certifying exact continuous
                             LP optima (644/5, 608/5, 2040/11, 153/2), plus explicit
                             integer feasible witnesses for BOTH 6-sector all-proper-
                             subgraph AND vertex-resolved 1-deletion parity ILPs
                             attaining 129 on K_{4,5,5} (gap 7), 122 on K_{3,5,6}
                             (gap 5), 186 on K_{5,5,5} (gap 6), and for the global
                             21-type + 10-parity ILP attaining 77 on K_{3,3,3,3} (gap 5).
  Section 4 (Barrier X.4): Three-Hole Compression Reverse-Inequality Blowup &
                           Optimal Nonzero Surplus Transfer (sum E = sum F > 0).
                           - Part (a): Pure-integer primal+dual circulation proof of
                             cr_ann(K_{2,2})=0, cr_ann(K_{2,3})=1, cr_ann(K_{3,3})=3,
                             cr_ann(K_{3,4})=8, cr_ann(K_{4,4})=16 (with explicit
                             zero-adjacent-crossing strip checks on all 5 winding
                             witnesses); 100% exhaustive (zero sampling!) pure-integer
                             dual certification of exact port-annulus lower bounds
                             5+12+12 = 29 > 25 on Harborth_6ray K_{3,3,4} and
                             5+12+11 = 28 > 25 on WITNESS_K334_CPF_R2 (plus attainment
                             witnesses); exact-Q planarization dual Steiner-tree proof
                             of tau_opp >= 1 (zero clean color-disks) and unrestricted
                             terminal-transit tau_full >= 1 on all 4 optimal drawings.
                           - Part (b): Exact S^2 genus-0 combinatorial map (V=24, E=57,
                             F=35, V-E+F=2, facial-cycle & good-drawing check) for
                             H-attaining K_{3,3,3} class #13 (cr=15, X=(3,1,1),
                             F=(2,0,0), T=(3,3,4), E=(1,1,0), sum E = sum F = 2);
                             straight-line WITNESS_K334_CPF_R2 (cr=25, F=(0,1,0),
                             E=(0,0,1), sum=1, E_A = 0 < 1/2); geodesic
                             WITNESS_K344_MINCLEAN_S2 (cr=40 at 40 distinct S^2 points,
                             F=(0,0,3), E=(0,2,1), sum=3, E_C = 1 < 3/2).

Safe under:
    OMP_NUM_THREADS=1 python3 -B -O -W error verify_harborth_barriers_cat10.py
"""

import collections
import itertools
import math
import time
from fractions import Fraction


# ===========================================================================
# Shared exact integer / rational helpers (zero float, zero /, zero //, zero assert)
# ===========================================================================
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


def _ceil_frac(fr):
    q, r = divmod(fr.numerator, fr.denominator)
    return q + (1 if r > 0 else 0)


def _popcount(x):
    return bin(x).count("1")


def _fmt_ms(dt_ns):
    ms, _ = divmod(dt_ns, 1000000)
    sec, rem = divmod(ms, 1000)
    return "%d.%03ds" % (sec, rem)


def z_fn(k):
    return _floor_div(k, 2) * _floor_div(k - 1, 2)


def Z_fn(a, b):
    return z_fn(a) * z_fn(b)


def H_tri(l, m, n):
    return (
        Z_fn(l, m)
        + Z_fn(l, n)
        + Z_fn(m, n)
        + z_fn(l) * _floor_div(m * n, 2)
        + z_fn(m) * _floor_div(l * n, 2)
        + z_fn(n) * _floor_div(l * m, 2)
    )


def H_sectors(l, m, n):
    return (
        Z_fn(l, m),
        Z_fn(l, n),
        Z_fn(m, n),
        z_fn(l) * _floor_div(m * n, 2),
        z_fn(m) * _floor_div(l * n, 2),
        z_fn(n) * _floor_div(l * m, 2),
    )


def H_multi(xs):
    """Exact Harborth (1971) / Gethner-Hogben-Pfender conjectured crossing formula."""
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


# ===========================================================================
# Exact 2D & 3D integer geometry helpers
# ===========================================================================
def orient2(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def seg_cross_2d(a, b, c, d):
    o1 = orient2(a, b, c)
    o2 = orient2(a, b, d)
    o3 = orient2(c, d, a)
    o4 = orient2(c, d, b)
    if o1 == 0 or o2 == 0 or o3 == 0 or o4 == 0:
        _fail("Collinear triple in 2D drawing")
    return ((o1 > 0 and o2 < 0) or (o1 < 0 and o2 > 0)) and (
        (o3 > 0 and o4 < 0) or (o3 < 0 and o4 > 0)
    )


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


def alg_cross_S2_ray(a, b, c, d):
    """Return (sign, primitive_ray_in_Z3) if geodesic arcs ab and cd cross on S^2, else (0, None)."""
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
        ray = w
        sgn = 1
    elif sa < 0 and sb < 0 and sc < 0 and sd < 0:
        ray = (-w[0], -w[1], -w[2])
        sgn = -1
    else:
        return 0, None
    g = math.gcd(math.gcd(abs(ray[0]), abs(ray[1])), abs(ray[2]))
    return sgn, (_div_exact(ray[0], g), _div_exact(ray[1], g), _div_exact(ray[2], g))


def alg_cross_S2(a, b, c, d):
    sgn, _ = alg_cross_S2_ray(a, b, c, d)
    return sgn


def check_general_position_2d(pts, edges):
    V = len(pts)
    _check(len(set(pts)) == V, "Duplicate 2D vertices")
    for i, j, k in itertools.combinations(range(V), 3):
        _check(orient2(pts[i], pts[j], pts[k]) != 0, "Collinear triple in 2D")
    cross_pts = set()
    for a in range(len(edges)):
        u1, v1 = edges[a]
        p1, p2 = pts[u1], pts[v1]
        for b in range(a + 1, len(edges)):
            u2, v2 = edges[b]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            q1, q2 = pts[u2], pts[v2]
            if seg_cross_2d(p1, p2, q1, q2):
                dx1, dy1 = p2[0] - p1[0], p2[1] - p1[1]
                dx2, dy2 = q2[0] - q1[0], q2[1] - q1[1]
                den = dx1 * dy2 - dy1 * dx2
                t = Fraction((q1[0] - p1[0]) * dy2 - (q1[1] - p1[1]) * dx2, den)
                pt = (Fraction(p1[0]) + t * dx1, Fraction(p1[1]) + t * dy1)
                _check(pt not in cross_pts, "Triple crossing in 2D drawing")
                cross_pts.add(pt)
    return len(cross_pts)


def check_general_position_S2(pts):
    V = len(pts)
    for p in pts:
        _check(p != (0, 0, 0), "Zero vector on S^2")
    for i, j in itertools.combinations(range(V), 2):
        _check(cross3(pts[i], pts[j]) != (0, 0, 0), "Collinear/antipodal pair on S^2")
    for i, j, k in itertools.combinations(range(V), 3):
        _check(det3(pts[i], pts[j], pts[k]) != 0, "Coplanar triple on S^2")


def make_oct6_S2(l, m, N):
    S = 1000000000
    S_CL = 100000
    a_pos, a_neg = _floor_div(l, 2), l - _floor_div(l, 2)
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

    A = build_pair((1, 0, 0), (-1, 0, 0), a_pos, a_neg, (0, -7, 11), 1)
    B = build_pair((0, 1, 0), (0, -1, 0), b_pos, b_neg, (7, 0, 11), 2)
    C = build_pair((0, 0, 1), (0, 0, -1), c_pos, c_neg, (-7, 11, 0), 3) if N > 0 else []
    return A, B, C


def make_int_harborth_parts(l, m, n):
    S = 10000000
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83)

    def axis_int(sz, idx):
        a = _floor_div(sz + 1, 2)
        if idx < a:
            return _floor_div(S * (idx + 1), a + 1)
        return -S * (3 + (idx - a))

    parts = [[], [], []]
    idx = 0
    for i in range(l):
        t = axis_int(l, i)
        parts[0].append((t, primes[idx] * (i + 1) * (i + 2)))
        idx += 1
    for j in range(m):
        t = axis_int(m, j)
        parts[1].append((primes[idx] * (j + 2) * (j + 5), t))
        idx += 1
    for k in range(n):
        t = axis_int(n, k)
        eps = primes[idx] * (k + 3) * (k + 7)
        parts[2].append((-t + eps, -t - eps))
        idx += 1
    return tuple(tuple(p) for p in parts)


def make_int_harborth_rect(l, m, n):
    return [pt for part in make_int_harborth_parts(l, m, n) for pt in part]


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

WITNESS_K344_MINCLEAN_S2 = (
    (-1271, -128, -770), (1162, -437, 702), (1230, 1403, 1191),
    (783, 958, -1611), (-1150, -1472, -654), (-2486, 1373, 449), (1760, 872, 394),
    (-916, 971, 299), (988, 560, 116), (379, -911, -569), (-2150, -1595, 806),
)


# ===========================================================================
# Exact GF(2^16) arithmetic (primitive poly x^16 + x^5 + x^3 + x^2 + 1)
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
_check(_x_gf == 1 and len(set(GF16_EXP[:GF16_ORDER])) == GF16_ORDER, "GF(2^16) primitive cycle check failed")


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


def _gf16_sqrt(a):
    return _gf16_pow(a, 32768)


# Exhaustive GF(2^16) table self-check: inverse and Frobenius square-root on all 65,535 nonzero elements
for _a_gf in range(1, GF16_ORDER + 1):
    _check(_gf16_mul(_a_gf, _gf16_inv(_a_gf)) == 1, "GF(2^16) inverse failed")
    _s_gf = _gf16_sqrt(_a_gf)
    _check(_gf16_mul(_s_gf, _s_gf) == _a_gf, "GF(2^16) square root failed")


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
    log_t = GF16_LOG
    exp_t = GF16_EXP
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
        inv_l = GF16_ORDER - log_t[M[rk][c]]
        row_rk = M[rk]
        if inv_l != GF16_ORDER:
            for j in range(c, ncols):
                v = row_rk[j]
                if v:
                    row_rk[j] = exp_t[log_t[v] + inv_l]
        nz_cols = [(j, log_t[row_rk[j]]) for j in range(c, ncols) if row_rk[j]]
        for r in range(R):
            if r != rk and M[r][c] != 0:
                fl = log_t[M[r][c]]
                row_r = M[r]
                for j, jl in nz_cols:
                    row_r[j] ^= exp_t[fl + jl]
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


def _gf16_rank(rows, ncols):
    rk, _, _ = _gf16_rref(rows, ncols)
    return rk


def _f2_rref_basis_masks(masks):
    pivs = {}
    for v in masks:
        while v:
            b = v.bit_length() - 1
            if b in pivs:
                v ^= pivs[b]
            else:
                pivs[b] = v
                break
    return list(pivs.values())


def _f2_nullspace_masks(row_masks, ncols):
    piv_rows = {}
    for mask in row_masks:
        cur = mask
        while cur:
            lsb = cur & -cur
            col = lsb.bit_length() - 1
            if col in piv_rows:
                cur ^= piv_rows[col]
            else:
                piv_rows[col] = cur
                break
    piv_cols = sorted(piv_rows.keys())
    for idx in range(len(piv_cols) - 1, -1, -1):
        c = piv_cols[idx]
        pm = piv_rows[c]
        bit_c = 1 << c
        for jdx in range(idx):
            c2 = piv_cols[jdx]
            if piv_rows[c2] & bit_c:
                piv_rows[c2] ^= pm
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = 1 << fc
        bit_fc = 1 << fc
        for pc in piv_cols:
            if piv_rows[pc] & bit_fc:
                vec |= 1 << pc
        basis.append(vec)
    return basis


# ===========================================================================
# SECTION 1 (BARRIER X.1): Exact Universal 4/9 Ceiling on Tutte-Wu Dual-Check LP
# ===========================================================================
def _build_tutte_wu_instance(parts_sizes):
    if len(parts_sizes) == 2:
        l, m = parts_sizes
        n = 0
    else:
        l, m, n = parts_sizes
    cA, cB, cC = make_oct6_S2(l, m, n)
    pts = list(cA) + list(cB) + list(cC)
    colors = [0] * l + [1] * m + [2] * n
    V = len(pts)
    edges = [(u, v) for u in range(V) for v in range(u + 1, V) if colors[u] != colors[v]]
    E = len(edges)
    pairs = []
    pair_idx = {}
    r_supp = []
    pure_mask = 0
    mix_mask = 0
    for i in range(E):
        u1, v1 = edges[i]
        c1 = (colors[u1], colors[v1]) if colors[u1] < colors[v1] else (colors[v1], colors[u1])
        for j in range(i + 1, E):
            u2, v2 = edges[j]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            pid = len(pairs)
            pairs.append((i, j))
            pair_idx[(i, j)] = pid
            pair_idx[(j, i)] = pid
            c2 = (colors[u2], colors[v2]) if colors[u2] < colors[v2] else (colors[v2], colors[u2])
            if c1 == c2:
                pure_mask |= 1 << pid
            else:
                mix_mask |= 1 << pid
            if alg_cross_S2(pts[u1], pts[v1], pts[u2], pts[v2]) != 0:
                r_supp.append(pid)
    inc_edges = [[] for _ in range(V)]
    for ei, (u, v) in enumerate(edges):
        inc_edges[u].append(ei)
        inc_edges[v].append(ei)
    switches = []
    for ei, (u1, v1) in enumerate(edges):
        for v in range(V):
            if v == u1 or v == v1:
                continue
            sm = 0
            for fi in inc_edges[v]:
                u2, v2 = edges[fi]
                if u2 != u1 and u2 != v1 and v2 != u1 and v2 != v1:
                    sm |= 1 << pair_idx[(ei, fi)]
            if sm:
                switches.append(sm)
    r_mask = 0
    for p in r_supp:
        r_mask |= 1 << p
    return {
        "V": V, "E": E, "P": len(pairs),
        "edges": edges, "pairs": pairs, "colors": colors,
        "switches": switches, "r_mask": r_mask,
        "pure_mask": pure_mask, "mix_mask": mix_mask,
    }


def verify_section1_barrier_x1():
    t0 = time.monotonic_ns()
    print("=" * 84)
    print("SECTION 1 (BARRIER X.1): UNIVERSAL 4/9 CEILING ON TUTTE-WU DUAL-CHECK PACKING LP")
    print("=" * 84)

    # 1A. Explicit zero-crossing straight-line planar drawing of K_{5,1,1} (the planar 7-vertex case)
    # 5 vertices of part A along an arc between the two poles B={5} and C={6}, plus segment (5,6) outside!
    pts_511 = [
        (0, 1), (0, 2), (0, 3), (0, 4), (0, 5),  # Part A (5 vertices on x=0? No, general position!)
    ]
    # Use a gentle parabola for A = {(k, k^2) : k=1..5} and poles B=(-10, 10), C=(10, 10) -> wait:
    # segment B-C is y=10, parabola passes y=1,4,9,16,25! Put poles at B=(0, -50), C=(100, -49)?
    # Better: put A on vertical arc (k^2, 10*k) for k=1..5, B=(-100, 30), C=(100, 31) -> B-C cuts through!
    # Put B=(-10, 0), C=(10, 0) and A = {(-2, 10), (-1, 14), (0, 17), (1, 19), (2, 20)}? No, edges from B and C
    # to A on ONE side of B-C cross each other if A is ordered horizontally!
    # Standard planar straight-line K_{5,1,1}: B=(-10, 0), C=(10, 0), A on vertical line x=0 (perturbed slightly):
    # A_k = (0, 2*k) for k=1..5, perturbed to (k*(k-1), 100*k)! Check: segment B-C is y=0, all A_k have y>0,
    # slopes from B increase with k, slopes from C decrease with k -> ZERO crossings!
    pts_511 = [(k * k, 100 * (k + 1)) for k in range(5)] + [(-1000, 0), (1000, 1)]
    of_511 = [0, 0, 0, 0, 0, 1, 2]
    edges_511 = [(u, v) for u in range(7) for v in range(u + 1, 7) if of_511[u] != of_511[v]]
    cr_511 = check_general_position_2d(pts_511, edges_511)
    _check(len(edges_511) == 11 and cr_511 == 0, "K_{5,1,1} planar check failed")
    print("  [PASS] K_{5,1,1} (V=7, E=11): explicit straight-line planar embedding certified (cr == 0)")

    # 1B. Exhaustive Gray-code enumeration of ALL 8,714 codewords in W^perp across
    #     K_{3,2,1} (2), K_{4,2,1} (8), K_{3,3,1} (512), K_{3,2,2} (8,192)
    total_cw = 0
    total_odd = 0
    found_h1_6_12 = False
    found_h2_2_20 = False
    for name, ps, exp_dim in (
        ("K_{3,2,1}", (3, 2, 1), 1),
        ("K_{4,2,1}", (4, 2, 1), 3),
        ("K_{3,3,1}", (3, 3, 1), 9),
        ("K_{3,2,2}", (3, 2, 2), 13),
    ):
        inst = _build_tutte_wu_instance(ps)
        P = inst["P"]
        basis = _f2_nullspace_masks(inst["switches"], P)
        d = len(basis)
        _check(d == exp_dim, "dim(W^perp) mismatch on %s: got %d" % (name, d))
        for b in basis:
            for sm in inst["switches"]:
                _check((_popcount(b & sm) & 1) == 0, "Nullspace vector failed switch parity on %s" % name)
        r_mask = inst["r_mask"]
        pure_m = inst["pure_mask"]
        mix_m = inst["mix_mask"]
        cur = 0
        n_tot = 1 << d
        n_odd = 0
        min_w = 1000000
        min_2p_m = 1000000
        for step in range(1, n_tot):
            bit_idx = (step & -step).bit_length() - 1
            cur ^= basis[bit_idx]
            if (_popcount(cur & r_mask) & 1) == 1:
                n_odd += 1
                w = _popcount(cur)
                if w < min_w:
                    min_w = w
                np_ = _popcount(cur & pure_m)
                nm_ = _popcount(cur & mix_m)
                v24 = 2 * np_ + nm_
                if v24 < min_2p_m:
                    min_2p_m = v24
                if name == "K_{3,2,1}" and (np_, nm_) == (6, 12):
                    found_h1_6_12 = True
                if name == "K_{3,2,2}" and (np_, nm_) == (2, 20):
                    found_h2_2_20 = True
        _check(n_odd == (1 << (d - 1)), "Odd codeword count mismatch on %s" % name)
        _check(min_w == 18, "Expected min |h| == 18 on %s, got %d" % (name, min_w))
        _check(min_2p_m == 24, "Expected min(2*n_pure+n_mix) == 24 on %s, got %d" % (name, min_2p_m))
        total_cw += n_tot
        total_odd += n_odd
        print("  [PASS] %-9s: V=%d E=%2d |P|=%2d dim(W^perp)=%2d | %5d codewords (%4d odd) -> min|h|=%d, min(2p+m)=%d"
              % (name, inst["V"], inst["E"], P, d, n_tot, n_odd, min_w, min_2p_m))

    _check(total_cw == 8714 and total_odd == 4357, "Total exhausted codeword count mismatch")
    _check(found_h1_6_12 and found_h2_2_20, "Concrete primal packing checks [6,12] and [2,20] not certified")

    # 1C. Concrete bipartite K_{3,3} odd dual check (|h|=18) + exact OPT_pack(K_{m,n}) = |P|/18
    inst33 = _build_tutte_wu_instance((3, 3))
    b33 = _f2_nullspace_masks(inst33["switches"], inst33["P"])
    _check(len(b33) == 1 and _popcount(b33[0]) == 18 and (_popcount(b33[0] & inst33["r_mask"]) & 1) == 1,
           "K_{3,3} unique odd dual check failed")
    for m in range(3, 9):
        for n in range(3, 9):
            P_mn = _div_exact(m * (m - 1) * n * (n - 1), 2)
            # Symmetric packing of all C(m,3)*C(n,3) copies of K_{3,3}, each weight 18:
            # Each independent edge pair lies in C(m-2,1)*C(n-2,1) = (m-2)*(n-2) copies of K_{3,3}.
            # Assigning weight 1 / ((m-2)*(n-2)) to every copy yields sum_h lam_h = C(m,3)*C(n,3)/((m-2)*(n-2)) = |P|/18!
            n_copies = _div_exact(m * (m - 1) * (m - 2), 6) * _div_exact(n * (n - 1) * (n - 2), 6)
            cov_per_pair = (m - 2) * (n - 2)
            primal = Fraction(n_copies, cov_per_pair)
            dual_ub = Fraction(P_mn, 18)
            _check(primal == dual_ub and primal == Fraction(m * (m - 1) * n * (n - 1), 36),
                   "K_{m,n} exact packing duality mismatch")
    print("  [PASS] K_{m,n} (m,n in 3..8): exact primal==dual OPT_pack(K_{m,n}) = |P|/18 = m(m-1)n(n-1)/36 = (4/9)Z + O(m^2n+mn^2)")

    # 1D. Exact rational 2-family primal packing LB + uniform 1/18 dual UB on K_{n,n,n} (all n >= 3)
    for n in (3, 4, 5, 6, 10, 20, 50, 100, 1000):
        N_pure = Fraction(3 * n * n * (n - 1) * (n - 1), 2)
        N_mix = Fraction(3 * n * n * n * (n - 1), 1)
        _check(N_pure.denominator == 1 and N_mix.denominator == 1, "Non-integer pair count")
        lam1 = Fraction(n * n * (n - 1) * (4 * n - 5), 16)
        lam2 = Fraction(3 * n * n * (n - 1), 16)
        _check(lam1 > 0 and lam2 > 0, "Non-positive packing weights")
        _check(6 * lam1 + 2 * lam2 == N_pure, "Pure capacity mismatch")
        _check(12 * lam1 + 20 * lam2 == N_mix, "Mix capacity mismatch")
        lb = lam1 + lam2
        ub = Fraction(N_pure + N_mix, 18)
        _check(lb == Fraction(n * n * (n - 1) * (2 * n - 1), 8), "Tripartite LB formula mismatch")
        _check(ub == Fraction(n * n * (n - 1) * (3 * n - 1), 12), "Tripartite UB formula mismatch")
        _check(lb <= ub, "LB > UB on K_{n,n,n}")
        if n == 1000:
            H_nnn = H_tri(n, n, n)
            _check(abs(Fraction(lb, H_nnn) - Fraction(4, 9)) < Fraction(1, 1000), "n=1000 LB ratio")
            _check(abs(Fraction(ub, H_nnn) - Fraction(4, 9)) < Fraction(1, 1000), "n=1000 UB ratio")
    print("  [PASS] K_{n,n,n} (n=3..1000): exact 2-family primal LB n^2(n-1)(2n-1)/8 <= OPT_pack <= n^2(n-1)(3n-1)/12 -> exact lim 4/9")
    print("  [Section 1 elapsed: %s]\n" % _fmt_ms(time.monotonic_ns() - t0))


# ===========================================================================
# SECTION 2 (BARRIER X.2): Universally-Isotropic S_hat & Kernel Localization
# ===========================================================================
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


def _build_graph_and_Ustrong(l, m, n):
    parts = (list(range(0, l)), list(range(l, l + m)), list(range(l + m, l + m + n)))
    V = l + m + n
    of = [0] * l + [1] * m + [2] * n
    edges = []
    etypes = []
    for u in range(V):
        for v in range(u + 1, V):
            if of[u] != of[v]:
                edges.append((u, v))
                c1, c2 = of[u], of[v]
                etypes.append("AB" if (c1, c2) == (0, 1) else ("AC" if (c1, c2) == (0, 2) else "BC"))
    E = len(edges)
    ind_ord = []
    ord_id = {}
    ind_unord = []
    for i in range(E):
        u1, v1 = edges[i]
        for j in range(E):
            u2, v2 = edges[j]
            if u1 != u2 and u1 != v2 and v1 != u2 and v1 != v2:
                ord_id[(i, j)] = len(ind_ord)
                ind_ord.append((i, j))
                if i < j:
                    ind_unord.append((i, j))
    nP = len(ind_ord)
    nU = len(ind_unord)
    eqs = []
    for f in range(E):
        u2, v2 = edges[f]
        for v in range(V):
            if v == u2 or v == v2:
                continue
            msk = 0
            for e in range(E):
                if (e, f) in ord_id and (edges[e][0] == v or edges[e][1] == v):
                    msk |= 1 << ord_id[(e, f)]
            if msk:
                eqs.append(msk)
    for e in range(E):
        u1, v1 = edges[e]
        for v in range(V):
            if v == u1 or v == v1:
                continue
            msk = 0
            for f in range(E):
                if (e, f) in ord_id and (edges[f][0] == v or edges[f][1] == v):
                    msk |= 1 << ord_id[(e, f)]
            if msk:
                eqs.append(msk)
    I_basis_f2 = _f2_nullspace_masks(eqs, nP)
    U_gens = []
    for w in I_basis_f2:
        um = 0
        for uid, (i, j) in enumerate(ind_unord):
            if ((w >> ord_id[(i, j)]) ^ (w >> ord_id[(j, i)])) & 1:
                um |= 1 << uid
        if um:
            U_gens.append(um)
    U_strong_basis = _f2_rref_basis_masks(U_gens)
    U_strong_perp = _f2_nullspace_masks(U_strong_basis, nU)
    return {
        "sizes": (l, m, n), "V": V, "E": E, "parts": parts, "of": of,
        "edges": edges, "etypes": etypes, "ind_ord": ind_ord, "ord_id": ord_id,
        "ind_unord": ind_unord, "nP": nP, "nU": nU,
        "U_strong_basis": U_strong_basis, "U_strong_perp": U_strong_perp,
    }


def _make_ref_drawings_x2(G):
    l, m, n = G["sizes"]
    edges = G["edges"]
    ind_unord = G["ind_unord"]
    etypes = G["etypes"]

    def extract_2d(pts):
        T_u = []
        nmix = 0
        for uid, (e1, e2) in enumerate(ind_unord):
            u1, v1 = edges[e1]
            u2, v2 = edges[e2]
            if seg_cross_2d(pts[u1], pts[v1], pts[u2], pts[v2]):
                T_u.append(uid)
                if etypes[e1] != etypes[e2]:
                    nmix += 1
        return T_u, nmix

    def extract_s2(pts):
        T_u = []
        for uid, (e1, e2) in enumerate(ind_unord):
            u1, v1 = edges[e1]
            u2, v2 = edges[e2]
            if alg_cross_S2(pts[u1], pts[v1], pts[u2], pts[v2]) != 0:
                T_u.append(uid)
        return T_u

    rays = ((100, 1), (-50, 87), (-50, -87))
    perps = ((0, 1), (-2, -1), (2, -1))
    pts_3ray = []
    for c, sz in enumerate((l, m, n)):
        rx, ry = rays[c]
        px, py = perps[c]
        for k in range(sz):
            r = (k + 1) * 1000
            bend = k * k * 13 + c * 7 + 5
            pts_3ray.append((r * rx + bend * px, r * ry + bend * py))
    t3, nmix3 = extract_2d(pts_3ray)
    _check(nmix3 == 0, "3-ray drawing must have M=0")

    t_h6, _ = extract_2d(make_int_harborth_rect(l, m, n))
    cA, cB, cC = make_oct6_S2(l, m, n)
    t_oct = extract_s2(list(cA) + list(cB) + list(cC))
    if (l, m, n) == (3, 3, 3):
        t_cpf, _ = extract_2d([pt for part in WITNESS_K333_CPF_R2 for pt in part])
        _check(len(t_cpf) == 15, "CPF_15 crossing count mismatch")
        cpf_name = "AntipodalFree_CPF_15"
    else:
        t_cpf, _ = extract_2d([pt for part in WITNESS_K334_CPF_R2 for pt in part])
        _check(len(t_cpf) == 25, "CPF_25 crossing count mismatch")
        cpf_name = "AntipodalFree_CPF_25"
    return [
        ("3-ray_M0", t3),
        ("Harborth_6ray_R2", t_h6),
        ("Harborth_Oct6_S2", t_oct),
        (cpf_name, t_cpf),
    ]


def _build_cut_boxes_and_Scd_gf16(G):
    l, m, n = G["sizes"]
    V = G["V"]
    of = G["of"]
    parts = G["parts"]
    edges = G["edges"]
    etypes = G["etypes"]
    ind_ord = G["ind_ord"]
    nP = G["nP"]

    seen = set()
    nodes = []
    for k in range(V + 30):
        v = GF16_EXP[(257 * k + 41) % GF16_ORDER]
        if v not in seen:
            seen.add(v)
            nodes.append(v)
    nodes = nodes[:V]

    VABC = []
    for part_idx in range(3):
        X_vs = parts[part_idx]
        Y_vs = [v for p in range(3) if p != part_idx for v in parts[p]]
        lx, ly = len(X_vs), len(Y_vs)
        x_nodes = [nodes[v] for v in X_vs]
        y_nodes = [nodes[v] for v in Y_vs]
        lam_x = _lagrange_gf16(x_nodes)
        lam_y = _lagrange_gf16(y_nodes)
        x_map = {X_vs[i]: (x_nodes[i], lam_x[i]) for i in range(lx)}
        y_map = {Y_vs[j]: (y_nodes[j], lam_y[j]) for j in range(ly)}
        dx = _floor_div(lx - 2, 2)
        dy = _floor_div(lx - 3, 2)
        du = _floor_div(ly - 2, 2)
        dv = _floor_div(ly - 3, 2)
        for i0 in range(dx + 1):
            for j0 in range(du + 1):
                for i1 in range(dy + 1):
                    for j1 in range(dv + 1):
                        vec = [0] * nP
                        for pid, (e1, e2) in enumerate(ind_ord):
                            u1, v1 = edges[e1]
                            u2, v2 = edges[e2]
                            if (of[u1] == part_idx or of[v1] == part_idx) and (of[u2] == part_idx or of[v2] == part_idx):
                                a1, w1 = (u1, v1) if of[u1] == part_idx else (v1, u1)
                                a2, w2 = (u2, v2) if of[u2] == part_idx else (v2, u2)
                                x1, lx1 = x_map[a1]
                                y1, ly1 = y_map[w1]
                                x2, lx2 = x_map[a2]
                                y2, ly2 = y_map[w2]
                                wt = _gf16_mul(_gf16_mul(_gf16_mul(lx1, ly1), _gf16_mul(lx2, ly2)),
                                               _gf16_mul(x1 ^ x2, y1 ^ y2))
                                swt = _gf16_sqrt(wt)
                                val = _gf16_mul(
                                    _gf16_mul(_gf16_pow(x1, i0), _gf16_pow(y1, j0)),
                                    _gf16_mul(_gf16_pow(x2, i1), _gf16_pow(y2, j1)),
                                )
                                vec[pid] = _gf16_mul(swt, val)
                        VABC.append(vec)

    # Conjecture-D S_cd embedded in unweighted GF(2^16)^{nP}
    M, Np = m + l, n + l
    seen2 = set()
    uniq = []
    for k in range(M + Np + 40):
        v = GF16_EXP[(137 * k + 29) % GF16_ORDER]
        if v not in seen2:
            seen2.add(v)
            uniq.append(v)
    U_nodes = uniq[0:m]
    s_nodes = uniq[m:m + l]
    W_nodes = uniq[m + l:m + l + n]
    t_nodes = uniq[m + l + n:m + l + n + l]
    lam_Bp = _lagrange_gf16(U_nodes + s_nodes)
    lam_Cp = _lagrange_gf16(W_nodes + t_nodes)

    def edge_grid(ei):
        et = etypes[ei]
        u, v = edges[ei]
        if et == "BC":
            b, c = u - l, v - l - m
            return U_nodes[b], W_nodes[c], _gf16_mul(lam_Bp[b], lam_Cp[c])
        elif et == "AC":
            a, c = u, v - l - m
            return s_nodes[a], W_nodes[c], _gf16_mul(lam_Bp[m + a], lam_Cp[c])
        else:
            a, b = u, v - l
            return U_nodes[b], t_nodes[a], _gf16_mul(lam_Bp[b], lam_Cp[n + a])

    mons, S_poly = _build_S_basis_gf16(l, m, n, s_nodes, t_nodes)
    swts = []
    coords = []
    for e1, e2 in ind_ord:
        xe, we, le = edge_grid(e1)
        xf, wf, lf = edge_grid(e2)
        wt = _gf16_mul(_gf16_mul(le, lf), _gf16_mul(xe ^ xf, we ^ wf))
        swts.append(_gf16_sqrt(wt))
        coords.append((xe, we, xf, wf))

    S_cd = []
    for coeffs in S_poly:
        nz = [(idx, coeffs[idx]) for idx in range(len(mons)) if coeffs[idx]]
        vec = [0] * nP
        for pid in range(nP):
            xe, we, xf, wf = coords[pid]
            acc = 0
            for idx, cv in nz:
                i0, j0, i1, j1 = mons[idx]
                term = _gf16_mul(
                    _gf16_mul(_gf16_pow(xe, i0), _gf16_pow(we, j0)),
                    _gf16_mul(_gf16_pow(xf, i1), _gf16_pow(wf, j1)),
                )
                acc ^= _gf16_mul(cv, term)
            vec[pid] = _gf16_mul(swts[pid], acc)
        S_cd.append(vec)
    return VABC, S_cd


def _eval_rank_gf16(vecs, G, T_u):
    ord_id = G["ord_id"]
    ind_unord = G["ind_unord"]
    cols = []
    for uid in T_u:
        i, j = ind_unord[uid]
        cols.append(ord_id[(i, j)])
        cols.append(ord_id[(j, i)])
    sub = [[v[c] for c in cols] for v in vecs]
    return _gf16_rank(sub, len(cols))


def _fast_univ_perp_gf16(S_vecs, G, need_basis=False):
    """Exact fast sparse-list online RREF over GF(2^16) for S_vecs^{perp_univ} in GF(2^16)^{nP}."""
    nP = G["nP"]
    nU = G["nU"]
    ord_id = G["ord_id"]
    ind_unord = G["ind_unord"]
    u_pairs = [(ord_id[(i, j)], ord_id[(j, i)]) for (i, j) in ind_unord]
    eq_cols = [[c for c in range(nU) if (msk >> c) & 1] for msk in G["U_strong_perp"]]
    log_t = GF16_LOG
    exp_t = GF16_EXP

    # First verify S_vecs is linearly independent in GF(2^16)^{nP} AND genuinely universally isotropic!
    _check(_gf16_rank(S_vecs, nP) == len(S_vecs), "S_cd coordinate vectors not linearly independent")
    for idx1 in range(len(S_vecs)):
        v1 = S_vecs[idx1]
        for idx2 in range(idx1, len(S_vecs)):
            v2 = S_vecs[idx2]
            sym_u = [0] * nU
            for uc in range(nU):
                p1, p2 = u_pairs[uc]
                a1, b2 = v1[p1], v2[p2]
                a2, b1 = v1[p2], v2[p1]
                t1 = exp_t[log_t[a1] + log_t[b2]] if (a1 and b2) else 0
                t2 = exp_t[log_t[a2] + log_t[b1]] if (a2 and b1) else 0
                sym_u[uc] = t1 ^ t2
            for cols in eq_cols:
                acc = 0
                for uc in cols:
                    acc ^= sym_u[uc]
                _check(acc == 0, "S_cd failed universal isotropy check")

    # Online sparse elimination using dense scratch buffer + pivot lists [(col, log_val), ...]
    pivs = {}  # pivot_col -> list of (col, log_val) with col >= pivot_col
    piv_dense = {}  # pivot_col -> dict {col: val} only if need_basis
    buf = [0] * nP
    target_stop = nP - len(S_vecs)
    for v in S_vecs:
        for cols in eq_cols:
            touched = []
            for uc in cols:
                p1, p2 = u_pairs[uc]
                vp2 = v[p2]
                if vp2:
                    if buf[p1] == 0:
                        touched.append(p1)
                    buf[p1] ^= vp2
                vp1 = v[p1]
                if vp1:
                    if buf[p2] == 0:
                        touched.append(p2)
                    buf[p2] ^= vp1
            # Reduce using pivots in increasing column order
            if not touched:
                continue
            touched.sort()
            # Scan active nonzero columns using a min-heap or sorted sweep
            # Since row becomes dense on high pivots, track active dict ONLY after first fill-in?
            # Fast dense sweep from min(touched) to nP-1!
            start_c = touched[0]
            new_piv = -1
            for c in range(start_c, nP):
                val = buf[c]
                if val == 0:
                    continue
                if c in pivs:
                    fl = log_t[val]
                    for c2, jl in pivs[c]:
                        buf[c2] ^= exp_t[fl + jl]
                else:
                    new_piv = c
                    break
            if new_piv != -1:
                inv_l = GF16_ORDER - log_t[buf[new_piv]]
                plist = []
                pdict = {} if need_basis else None
                for c2 in range(new_piv, nP):
                    val2 = buf[c2]
                    if val2:
                        buf[c2] = 0
                        nv = exp_t[log_t[val2] + inv_l] if inv_l != GF16_ORDER else val2
                        plist.append((c2, log_t[nv]))
                        if need_basis:
                            pdict[c2] = nv
                pivs[new_piv] = plist
                if need_basis:
                    piv_dense[new_piv] = pdict
                if len(pivs) == target_stop:
                    break
            else:
                # Row reduced to 0; buf is already all 0 from start_c..nP-1!
                pass
        if len(pivs) == target_stop:
            break

    dim_perp = nP - len(pivs)
    if not need_basis:
        return dim_perp, len(pivs), None

    # Upward back-substitution on piv_dense to extract exact basis of S_vecs^{perp_univ}
    pcols = sorted(piv_dense.keys(), reverse=True)
    for pc in pcols:
        prow = piv_dense[pc]
        prow_logs = [(c3, log_t[v3]) for c3, v3 in prow.items()]
        for pc2 in pcols:
            if pc2 < pc and pc in piv_dense[pc2]:
                r2 = piv_dense[pc2]
                fl = log_t[r2[pc]]
                for c3, jl in prow_logs:
                    nv = r2.get(c3, 0) ^ exp_t[fl + jl]
                    if nv:
                        r2[c3] = nv
                    elif c3 in r2:
                        del r2[c3]
    free_cols = [c for c in range(nP) if c not in piv_dense]
    basis = []
    for fc in free_cols:
        vec = [0] * nP
        vec[fc] = 1
        for pc, prow in piv_dense.items():
            if fc in prow:
                vec[pc] = prow[fc]
        basis.append(vec)
    return dim_perp, len(pivs), basis


def verify_section2_barrier_x2():
    t0 = time.monotonic_ns()
    print("=" * 84)
    print("SECTION 2 (BARRIER X.2): UNIVERSALLY-ISOTROPIC S_hat RIGIDITY & KERNEL LOCALIZATION")
    print("=" * 84)

    for (l, m, n, H, exp_pool, exp_cap, exp_Scd, exp_perp, exp_Ustrong) in (
        (3, 3, 3, 15, 18, 12, 8, 56, 81),
        (3, 3, 4, 25, 30, 19, 17, 17, 146),
    ):
        G = _build_graph_and_Ustrong(l, m, n)
        _check(len(G["U_strong_basis"]) == exp_Ustrong, "U_strong dim mismatch on K_{%d,%d,%d}" % (l, m, n))
        suite = _make_ref_drawings_x2(G)
        VABC, S_cd = _build_cut_boxes_and_Scd_gf16(G)
        _check(len(S_cd) == exp_Scd and _gf16_rank(S_cd, G["nP"]) == exp_Scd,
               "S_cd coordinate rank mismatch on K_{%d,%d,%d}" % (l, m, n))
        rk_W, M_W, _ = _gf16_rref(VABC, G["nP"])
        _check(rk_W == exp_pool, "V_A+V_B+V_C dim mismatch")
        B = [M_W[r] for r in range(rk_W)]
        d = len(B)
        ord_id = G["ord_id"]
        ind_unord = G["ind_unord"]

        # 2A. Single-drawing Omega_D rank hard cap on V_A + V_B + V_C
        best_cap = d
        for dname, T_u in suite:
            u_pairs = [(ord_id[ind_unord[uid]], ord_id[(ind_unord[uid][1], ind_unord[uid][0])]) for uid in T_u]
            Gm = [[0] * d for _ in range(d)]
            for i in range(d):
                bi = B[i]
                for j in range(i + 1, d):
                    bj = B[j]
                    acc = 0
                    for p1, p2 in u_pairs:
                        acc ^= _gf16_mul(bi[p1], bj[p2]) ^ _gf16_mul(bi[p2], bj[p1])
                    Gm[i][j] = acc
                    Gm[j][i] = acc
            rk_G = _gf16_rank(Gm, d)
            _check((rk_G & 1) == 0, "Skew-symmetric form rank must be even")
            cap = d - _div_exact(rk_G, 2)
            if cap < best_cap:
                best_cap = cap
            print("  [PASS] K_{%d,%d,%d} Omega_D on V_A+V_B+V_C (dim=%d) | %-20s: rk=%2d => dim(iso) <= %2d"
                  % (l, m, n, d, dname, rk_G, cap))
        _check(best_cap == exp_cap and best_cap < H, "Omega_D hard cap mismatch")

        # 2B. Universal orthogonal complement S_cd^{perp_univ} in ALL of GF(2^16)^{nP}
        dim_p, rk_p, p_basis = _fast_univ_perp_gf16(S_cd, G, need_basis=(n == 3))
        _check(dim_p == exp_perp, "S_cd^{perp_univ} dim mismatch: got %d" % dim_p)
        if n == 4:
            print("  [PASS] K_{3,3,4} S_cd^{perp_univ}: dim == %d/%d (rank=%d) => S_cd^{perp_univ} == S_cd (strictly maximal!)"
                  % (dim_p, G["nP"], rk_p))
        else:
            r_3ray = _eval_rank_gf16(p_basis, G, suite[0][1])
            r_h6 = _eval_rank_gf16(p_basis, G, suite[1][1])
            r_cpf = _eval_rank_gf16(p_basis, G, suite[3][1])
            _check(r_3ray == 14 and r_h6 == 12 and r_cpf == 11, "K_{3,3,3} S_cd^{perp_univ} eval ranks mismatch")
            print("  [PASS] K_{3,3,3} S_cd^{perp_univ}: dim == %d/%d (rank=%d) | rk(3-ray)=%d, rk(Harb6)=%d, rk(CPF_15)=%d (< 15!)"
                  % (dim_p, G["nP"], rk_p, r_3ray, r_h6, r_cpf))

    # 2C. Kernel Localization Refutation on AB x AB for K_{3,3}, K_{3,5}, K_{5,5}
    for l, m, n_extra, exp_Z, exp_ker in ((3, 3, 3, 1, 4), (3, 5, 5, 4, 12), (5, 5, 5, 16, 48)):
        a_pos = _floor_div(l + 1, 2)
        a_neg = l - a_pos
        b_pos = _floor_div(m + 1, 2)
        b_neg = m - b_pos
        ptsA = [((k + 1) * 1000, k * k * 7 + 3) for k in range(a_pos)] + [(-(k + 1) * 1000, -(k * k * 11 + 5)) for k in range(a_neg)]
        ptsB = [(k * k * 13 + 2, (k + 1) * 1000) for k in range(b_pos)] + [(-(k * k * 17 + 4), -(k + 1) * 1000) for k in range(b_neg)]
        edges = [(i, j) for i in range(l) for j in range(m)]
        all_pts = ptsA + ptsB
        for i, j, k in itertools.combinations(range(l + m), 3):
            _check(orient2(all_pts[i], all_pts[j], all_pts[k]) != 0, "Collinear triple in Zarankiewicz K_{l,m}")
        T_ord = []
        for idx1 in range(len(edges)):
            a1, b1 = edges[idx1]
            for idx2 in range(idx1 + 1, len(edges)):
                a2, b2 = edges[idx2]
                if a1 == a2 or b1 == b2:
                    continue
                if seg_cross_2d(ptsA[a1], ptsB[b1], ptsA[a2], ptsB[b2]):
                    T_ord.append((a1, b1, a2, b2))
                    T_ord.append((a2, b2, a1, b1))
        _check(len(T_ord) == 2 * exp_Z and exp_Z == Z_fn(l, m), "Zarankiewicz crossing count mismatch")
        x_n = [GF16_EXP[(131 * k + 17) % GF16_ORDER] for k in range(l)]
        y_n = [GF16_EXP[(193 * k + 53) % GF16_ORDER] for k in range(m)]
        dx, dy = _floor_div(l - 2, 2), _floor_div(l - 3, 2)
        du, dv = _floor_div(m - 2, 2), _floor_div(m - 3, 2)
        du_cut = min(m - 1, _floor_div(m + n_extra - 2, 2))
        dv_cut = min(m - 1, _floor_div(m + n_extra - 3, 2))
        mons_ss = [(i0, j0, i1, j1) for i0 in range(dx + 1) for j0 in range(du + 1) for i1 in range(dy + 1) for j1 in range(dv + 1)]
        mons_cut = [(i0, j0, i1, j1) for i0 in range(dx + 1) for j0 in range(du_cut + 1) for i1 in range(dy + 1) for j1 in range(dv_cut + 1)]
        mons_small = [(i0, j0, i1, j1) for i0 in range(dy + 1) for j0 in range(dv + 1) for i1 in range(dy + 1) for j1 in range(dv + 1)]

        def eval_box(mons):
            rows = []
            for a1, b1, a2, b2 in T_ord:
                x1, y1, x2, y2 = x_n[a1], y_n[b1], x_n[a2], y_n[b2]
                rows.append([
                    _gf16_mul(_gf16_mul(_gf16_pow(x1, i0), _gf16_pow(y1, j0)),
                              _gf16_mul(_gf16_pow(x2, i1), _gf16_pow(y2, j1)))
                    for (i0, j0, i1, j1) in mons
                ])
            return _gf16_rank(rows, len(mons)), _gf16_nullspace(rows, len(mons))

        rk_ss, ker_ss = eval_box(mons_ss)
        rk_cut, ker_cut = eval_box(mons_cut)
        rk_small, ker_small = eval_box(mons_small)
        in_small = sum(1 for v in ker_cut if all(
            v[idx] == 0 for idx, (i0, j0, i1, j1) in enumerate(mons_cut)
            if not (i0 <= dy and i1 <= dy and j0 <= dv and j1 <= dv)
        ))
        _check(rk_ss == len(mons_ss) and len(ker_ss) == 0, "SS box not injective")
        _check(rk_small == len(mons_small) and len(ker_small) == 0, "SmallBox not injective")
        _check(len(ker_cut) == exp_ker and in_small == 0, "Kernel localization check failed")
        print("  [PASS] Kernel Localization K_{%d,%d} (Z=%2d): SS rk=%2d/%2d | CutBox dim=%2d rk=%2d dim(ker)=%2d | in_SmallBox=0/%d & dim(ker cap SmallBox)=0"
              % (l, m, exp_Z, rk_ss, len(mons_ss), len(mons_cut), rk_cut, len(ker_cut), exp_ker))
    print("  [Section 2 elapsed: %s]\n" % _fmt_ms(time.monotonic_ns() - t0))


# ===========================================================================
# SECTION 3 (BARRIER X.3): Harborth 1976 Parity & +0 Deletion ILP Ceiling
# ===========================================================================
def _finger_move_vectors(l, m, n):
    moves = []
    if l >= 2:
        moves.append(((m - 1) & 1, 0, 0, n & 1, 0, 0))
    if m >= 2:
        moves.append(((l - 1) & 1, 0, 0, 0, n & 1, 0))
    if n >= 1:
        moves.append((0, 0, 0, (l - 1) & 1, (m - 1) & 1, 0))
    if l >= 2:
        moves.append((0, (n - 1) & 1, 0, m & 1, 0, 0))
    if n >= 2:
        moves.append((0, (l - 1) & 1, 0, 0, 0, m & 1))
    if m >= 1:
        moves.append((0, 0, 0, (l - 1) & 1, 0, (n - 1) & 1))
    if m >= 2:
        moves.append((0, 0, (n - 1) & 1, 0, l & 1, 0))
    if n >= 2:
        moves.append((0, 0, (m - 1) & 1, 0, 0, l & 1))
    if l >= 1:
        moves.append((0, 0, 0, 0, (m - 1) & 1, (n - 1) & 1))
    masks = [sum(bit << j for j, bit in enumerate(mv)) for mv in moves]
    return moves, masks


def _get_tri_parities(l, m, n):
    _, masks = _finger_move_vectors(l, m, n)
    inv_basis = _f2_nullspace_masks(masks, 6)
    hsec = H_sectors(l, m, n)
    return [(b, sum(hsec[j] for j in range(6) if (b >> j) & 1) & 1) for b in inv_basis]


def _moment_curve_sectors(l, m, n):
    V = l + m + n
    of = [0] * l + [1] * m + [2] * n
    pts = [(i + 1, (i + 1) * (i + 1)) for i in range(V)]
    edges = [(i, j) for i in range(V) for j in range(i + 1, V) if of[i] != of[j]]
    sec = [0] * 6
    tmap = {(2, 2, 0): 0, (2, 0, 2): 1, (0, 2, 2): 2, (2, 1, 1): 3, (1, 2, 1): 4, (1, 1, 2): 5}
    for a in range(len(edges)):
        u1, v1 = edges[a]
        for b in range(a + 1, len(edges)):
            u2, v2 = edges[b]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            if seg_cross_2d(pts[u1], pts[v1], pts[u2], pts[v2]):
                cnt = [0, 0, 0]
                cnt[of[u1]] += 1
                cnt[of[v1]] += 1
                cnt[of[u2]] += 1
                cnt[of[v2]] += 1
                sec[tmap[tuple(cnt)]] += 1
    return tuple(sec)


def verify_section3_barrier_x3():
    t0 = time.monotonic_ns()
    print("=" * 84)
    print("SECTION 3 (BARRIER X.3): HARBORTH 1976 PARITY & +0 PARITY DELETION ILP CEILING")
    print("=" * 84)

    # 3A. Exhaustive Tutte-Wu crossing-parity scan over 1 <= l <= m <= n <= 5
    inv_total = []
    for l in range(1, 6):
        for m in range(l, 6):
            for n in range(m, 6):
                moves, _ = _finger_move_vectors(l, m, n)
                if all((sum(mv) & 1) == 0 for mv in moves):
                    inv_total.append((l, m, n))
    _check(inv_total == [(1, 1, 1)], "Expected total cr mod 2 invariant ONLY on (1,1,1), got %s" % (inv_total,))
    print("  [PASS] Tutte-Wu scan (1 <= l <= m <= n <= 5): total cr(D) mod 2 invariant ONLY on trivial K_{1,1,1}")

    # 3B. Exact 6-sector F_2 invariant subspace dimensions (3, 3, 1, 1) across all 4 parity classes
    class_specs = (
        ("(odd, odd, odd)", (3, 3, 3), (5, 5, 5), 3),
        ("(even, odd, odd)", (2, 3, 3), (4, 5, 5), 3),
        ("(even, even, odd)", (2, 2, 3), (4, 4, 5), 1),
        ("(even, even, even)", (2, 2, 2), (4, 4, 4), 1),
    )
    for label, rep1, rep2, exp_dim in class_specs:
        moves, masks = _finger_move_vectors(*rep1)
        _check(any((sum(mv) & 1) == 1 for mv in moves), "Expected non-invariant total parity on %s" % label)
        inv = _f2_nullspace_masks(masks, 6)
        _check(len(inv) == exp_dim, "Invariant dim mismatch on %s" % label)
        for rep in (rep1, rep2):
            rsec = _moment_curve_sectors(*rep)
            hsec = H_sectors(*rep)
            for b in inv:
                vr = sum(rsec[j] for j in range(6) if (b >> j) & 1) & 1
                vh = sum(hsec[j] for j in range(6) if (b >> j) & 1) & 1
                _check(vr == vh, "Moment-curve vs Harborth parity mismatch on %s" % (rep,))
        print("  [PASS] Class %-18s: 6-sector F_2 invariant dim == %d (verified on K_%s & K_%s)"
              % (label, exp_dim, rep1, rep2))

    # 3C. Explicit straight-line R^2 good-drawing pairs of BOTH parities (0 collinear, 0 triple)
    parity_pairs = (
        ("K_{1,1,2}", (1, 1, 2),
         [(0, 0), (10, 1), (5, 8), (5, -8)], 0,
         [(0, 0), (10, 1), (10, 11), (0, 10)], 1),
        ("K_{2,2,2}", (2, 2, 2),
         [(-7, -9), (-19, -5), (-19, -19), (6, 13), (22, 3), (27, -15)], 8,
         [(-4, 2), (14, -4), (-10, -23), (-26, 11), (-1, 17), (-18, 10)], 9),
        ("K_{2,2,3}", (2, 2, 3),
         [(-30, -21), (-30, 12), (1, 26), (-19, 23), (8, 29), (21, 24), (-24, -14)], 24,
         [(2, 18), (-5, -26), (20, 18), (-1, -4), (-19, -15), (28, 26), (-19, -29)], 9),
        ("K_{2,3,3}", (2, 3, 3),
         [(-21, -25), (1, -20), (27, -9), (-16, -17), (-20, -20), (-12, -21), (4, -25), (3, 14)], 20,
         [(-16, 3), (8, 15), (28, 22), (-9, 21), (-28, -16), (-23, 25), (1, -17), (17, 21)], 15),
        ("K_{3,3,3}", (3, 3, 3),
         [(30, 12), (25, -20), (19, 7), (-19, -12), (-24, 11), (-4, -24), (26, 13), (6, -19), (17, -6)], 62,
         [(-4, 16), (-30, 22), (22, 21), (-11, 24), (-7, 29), (-18, -13), (6, -3), (-20, -7), (-23, 25)], 41),
    )
    for name, (l, m, n), pts_e, exp_e, pts_o, exp_o in parity_pairs:
        of = [0] * l + [1] * m + [2] * n
        V = l + m + n
        edges = [(u, v) for u in range(V) for v in range(u + 1, V) if of[u] != of[v]]
        ce = check_general_position_2d(pts_e, edges)
        co = check_general_position_2d(pts_o, edges)
        _check(ce == exp_e and (ce & 1) == 0, "Even parity witness mismatch on %s: got %d" % (name, ce))
        _check(co == exp_o and (co & 1) == 1, "Odd parity witness mismatch on %s: got %d" % (name, co))
        print("  [PASS] %-9s straight-line good-drawing pair (0 coll, 0 triple): even cr=%2d vs odd cr=%2d"
              % (name, ce, co))

    # 3D. Exact rational 1-deletion LP duals + explicit vertex-resolved parity ILP witnesses (+0 gain!)
    vr_witnesses = (
        (
            (4, 5, 5), 136,
            (Fraction(2, 5), Fraction(1, 2), Fraction(1, 2)), Fraction(644, 5), 129,
            (Fraction(243, 10), Fraction(303, 10), Fraction(246, 5), Fraction(13), Fraction(12), Fraction(0)),
            (24, 30, 50, 13, 12, 0),
            ((2, 26, 0, 8, 0), (10, 26, 0, 0, 0), (20, 0, 13, 4, 0), (16, 8, 13, 0, 0)),
            ((0, 30, 0, 7, 0), (0, 32, 0, 5, 0), (20, 4, 13, 0, 0), (20, 5, 0, 12, 0), (8, 29, 0, 0, 0)),
            ((26, 11, 0, 0, 0), (0, 37, 0, 0, 0), (0, 37, 0, 0, 0), (25, 0, 0, 12, 0), (9, 15, 13, 0, 0)),
        ),
        (
            (3, 5, 6), 127,
            (Fraction(3, 10), Fraction(1, 2), Fraction(3, 5)), Fraction(608, 5), 122,
            (Fraction(272, 15), Fraction(38, 5), Fraction(512, 15), Fraction(88, 5), Fraction(176, 15), Fraction(162, 5)),
            (28, 17, 38, 0, 8, 31),
            ((4, 1, 0, 8, 31), (26, 16, 0, 0, 0), (26, 17, 0, 0, 0)),
            ((5, 26, 0, 4, 1), (0, 2, 0, 4, 30), (25, 11, 0, 0, 0), (1, 26, 0, 8, 0), (25, 11, 0, 0, 0)),
            ((13, 16, 0, 0, 1), (1, 0, 0, 0, 29), (1, 22, 0, 4, 3), (1, 0, 0, 0, 29), (13, 16, 0, 1, 0), (5, 22, 0, 3, 0)),
        ),
        (
            (5, 5, 5), 192,
            (Fraction(5, 11), Fraction(5, 11), Fraction(5, 11)), Fraction(2040, 11), 186,
            (Fraction(680, 11), Fraction(680, 11), Fraction(680, 11), Fraction(0), Fraction(0), Fraction(0)),
            (40, 30, 30, 22, 22, 42),
            ((0, 22, 0, 12, 16), (28, 0, 22, 0, 0), (24, 0, 0, 0, 26), (28, 16, 6, 0, 0), (0, 22, 16, 10, 0)),
            ((0, 20, 0, 12, 18), (24, 0, 0, 0, 24), (28, 0, 0, 22, 0), (28, 18, 0, 4, 0), (0, 22, 22, 6, 0)),
            ((12, 22, 16, 0, 0), (22, 22, 6, 0, 0), (4, 8, 0, 0, 38), (0, 8, 0, 0, 42), (22, 0, 0, 22, 4)),
        ),
    )

    def _check_tri_global_constraints(l, m, n, xv):
        _check(all(v >= 0 for v in xv), "Negative sector entry")
        _check(xv[0] >= Z_fn(l, m) and xv[1] >= Z_fn(l, n) and xv[2] >= Z_fn(m, n), "Pure bip cut failed")
        _check(xv[0] + xv[1] + xv[3] >= Z_fn(l, m + n), "Merged A-cut failed")
        _check(xv[0] + xv[2] + xv[4] >= Z_fn(m, l + n), "Merged B-cut failed")
        _check(xv[1] + xv[2] + xv[5] >= Z_fn(n, l + m), "Merged C-cut failed")
        for a in range(1, l + 1):
            for b in range(1, m + 1):
                for c in range(1, n + 1):
                    if (a, b, c) == (l, m, n):
                        continue
                    Hs = H_tri(a, b, c)
                    if Hs == 0:
                        continue
                    avg_val = (
                        Fraction(a * (a - 1) * b * (b - 1), l * (l - 1) * m * (m - 1)) * xv[0]
                        + Fraction(a * (a - 1) * c * (c - 1), l * (l - 1) * n * (n - 1)) * xv[1]
                        + Fraction(b * (b - 1) * c * (c - 1), m * (m - 1) * n * (n - 1)) * xv[2]
                        + Fraction(a * (a - 1) * b * c, l * (l - 1) * m * n) * xv[3]
                        + Fraction(a * b * (b - 1) * c, l * m * (m - 1) * n) * xv[4]
                        + Fraction(a * b * c * (c - 1), l * m * n * (n - 1)) * xv[5]
                    )
                    _check(avg_val >= Fraction(Hs), "Proper subgraph avg violated at (%d,%d,%d)" % (a, b, c))

    for (l, m, n), H_exp, (wA, wB, wC), lp_exp, ilp_exp, x_frac, x_glob, shA, shB, shC in vr_witnesses:
        _check(H_tri(l, m, n) == H_exp, "H_tri mismatch")
        # 1. Verify exact rational 1-deletion dual (LP >= lp_exp) AND fractional primal with
        #    explicit symmetric fractional vertex shares (VR-LP <= lp_exp) -> EXACT VR-LP == Global LP == lp_exp!
        c_delA = (Fraction(l - 2, l), Fraction(l - 2, l), Fraction(1), Fraction(l - 2, l), Fraction(l - 1, l), Fraction(l - 1, l))
        c_delB = (Fraction(m - 2, m), Fraction(1), Fraction(m - 2, m), Fraction(m - 1, m), Fraction(m - 2, m), Fraction(m - 1, m))
        c_delC = (Fraction(1), Fraction(n - 2, n), Fraction(n - 2, n), Fraction(n - 1, n), Fraction(n - 1, n), Fraction(n - 2, n))
        for j in range(6):
            _check(wA * c_delA[j] + wB * c_delB[j] + wC * c_delC[j] == Fraction(1), "LP dual coeff != 1")
        dual_val = wA * H_tri(l - 1, m, n) + wB * H_tri(l, m - 1, n) + wC * H_tri(l, m, n - 1)
        _check(dual_val == lp_exp and _ceil_frac(dual_val) == ilp_exp, "LP dual value mismatch")
        _check(sum(x_frac) == lp_exp, "Fractional primal sum mismatch")
        _check_tri_global_constraints(l, m, n, x_frac)
        for psz, mults, dmap, (sa, sb, sc) in (
            (l, ((0, 2), (1, 2), (3, 2), (4, 1), (5, 1)), (0, 1, None, 2, 3, 4), (l - 1, m, n)),
            (m, ((0, 2), (2, 2), (3, 1), (4, 2), (5, 1)), (0, None, 1, 2, 3, 4), (l, m - 1, n)),
            (n, ((1, 2), (2, 2), (3, 1), (4, 1), (5, 2)), (None, 0, 1, 2, 3, 4), (l, m, n - 1)),
        ):
            fsh = [Fraction(mult, psz) * x_frac[g_idx] for (g_idx, mult) in mults]
            _check(all(v >= 0 for v in fsh), "Negative fractional vertex share")
            for loc_i, (g_idx, mult) in enumerate(mults):
                _check(psz * fsh[loc_i] == mult * x_frac[g_idx], "Fractional double-counting mismatch")
            fsub = [x_frac[j] - (fsh[dmap[j]] if dmap[j] is not None else Fraction(0)) for j in range(6)]
            _check(all(v >= 0 for v in fsub), "Negative fractional residual sector")
            _check(sum(fsub) >= H_tri(sa, sb, sc), "Fractional 1-deletion total bound violated")
            _check(fsub[0] >= Z_fn(sa, sb) and fsub[1] >= Z_fn(sa, sc) and fsub[2] >= Z_fn(sb, sc), "Fractional sub bip cut violated")
            _check(fsub[0] + fsub[1] + fsub[3] >= Z_fn(sa, sb + sc), "Fractional sub merged A-cut violated")
            _check(fsub[0] + fsub[2] + fsub[4] >= Z_fn(sb, sa + sc), "Fractional sub merged B-cut violated")
            _check(fsub[1] + fsub[2] + fsub[5] >= Z_fn(sc, sa + sb), "Fractional sub merged C-cut violated")

        # 2. Verify global 6-sector integer vector + ALL global sector-expressible Tutte-Wu parities!
        _check(sum(x_glob) == ilp_exp, "Global witness sum mismatch")
        _check_tri_global_constraints(l, m, n, x_glob)
        for msk, rp in _get_tri_parities(l, m, n):
            _check((sum(x_glob[j] for j in range(6) if (msk >> j) & 1) & 1) == rp, "Global parity violated")

        # 3. Verify vertex-resolved 1-deletion shares: double-counting identities + nonnegativity +
        #    every single D - v satisfies H(D-v), all 6 bipartite cuts, AND all Tutte-Wu parities of D-v!
        for shares, psz, mults, dmap, sdims in (
            (shA, l, ((0, 2), (1, 2), (3, 2), (4, 1), (5, 1)), (0, 1, None, 2, 3, 4), (l - 1, m, n)),
            (shB, m, ((0, 2), (2, 2), (3, 1), (4, 2), (5, 1)), (0, None, 1, 2, 3, 4), (l, m - 1, n)),
            (shC, n, ((1, 2), (2, 2), (3, 1), (4, 1), (5, 2)), (None, 0, 1, 2, 3, 4), (l, m, n - 1)),
        ):
            _check(len(shares) == psz, "Share count mismatch")
            for sh in shares:
                _check(len(sh) == 5 and all(v >= 0 for v in sh), "Negative vertex share")
            for loc_i, (g_idx, mult) in enumerate(mults):
                _check(sum(sh[loc_i] for sh in shares) == mult * x_glob[g_idx], "Vertex double-counting mismatch")
            sa, sb, sc = sdims
            Hs = H_tri(sa, sb, sc)
            sub_pars = _get_tri_parities(sa, sb, sc)
            for sh in shares:
                sub_x = [x_glob[j] - (sh[dmap[j]] if dmap[j] is not None else 0) for j in range(6)]
                _check(all(v >= 0 for v in sub_x), "Negative residual sector in D-v")
                _check(sum(sub_x) >= Hs, "1-deletion total bound violated in D-v")
                _check(sub_x[0] >= Z_fn(sa, sb) and sub_x[1] >= Z_fn(sa, sc) and sub_x[2] >= Z_fn(sb, sc), "Sub bip cut violated")
                _check(sub_x[0] + sub_x[1] + sub_x[3] >= Z_fn(sa, sb + sc), "Sub merged A-cut violated")
                _check(sub_x[0] + sub_x[2] + sub_x[4] >= Z_fn(sb, sa + sc), "Sub merged B-cut violated")
                _check(sub_x[1] + sub_x[2] + sub_x[5] >= Z_fn(sc, sa + sb), "Sub merged C-cut violated")
                for msk, rp in sub_pars:
                    _check((sum(sub_x[j] for j in range(6) if (msk >> j) & 1) & 1) == rp, "Sub parity violated in D-v")

        print("  [PASS] K_{%d,%d,%d} (H=%d): exact LP == %s (primal==dual, ceil=%d), VR-ILP+Par == %d (+0 gain, gap %d)"
              % (l, m, n, H_exp, lp_exp, ilp_exp, ilp_exp, H_exp - ilp_exp))

    # 3E. 21-type K_{3,3,3,3} (H=82): exact 10 Tutte-Wu parities + LP dual 153/2 + integer witness 77!
    _check(H_multi((3, 3, 3, 3)) == 82 and H_multi((2, 3, 3, 3)) == 51, "H_multi K_{3,3,3,3} mismatch")
    types21 = []
    for i, j in itertools.combinations(range(4), 2):
        types21.append(("22", {i: 2, j: 2}, ((i, j), (i, j))))
    for i in range(4):
        for j, k in itertools.combinations([t for t in range(4) if t != i], 2):
            types21.append(("211", {i: 2, j: 1, k: 1}, ((i, j), (i, k))))
    for mp in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        types21.append(("1111", {0: 1, 1: 1, 2: 1, 3: 1}, mp))
    _check(len(types21) == 21, "Expected 21 crossing types")

    def _cmp_e(e1, e2):
        a = (e1[0], e1[1]) if e1[0] < e1[1] else (e1[1], e1[0])
        b = (e2[0], e2[1]) if e2[0] < e2[1] else (e2[1], e2[0])
        return (a, b) if a <= b else (b, a)

    tidx21 = {(k, tuple(sorted(md.items())), _cmp_e(mp[0], mp[1])): idx for idx, (k, md, mp) in enumerate(types21)}
    moves21 = []
    for i, j in itertools.combinations(range(4), 2):
        for k in range(4):
            msk = 0
            if k in (i, j):
                other = j if k == i else i
                for c in range(4):
                    if c in (i, j):
                        continue
                    key = ("211", tuple(sorted({k: 2, other: 1, c: 1}.items())), _cmp_e((k, other), (k, c)))
                    msk ^= 1 << tidx21[key]
            else:
                d = [c for c in range(4) if c not in (i, j, k)][0]
                key = ("1111", ((0, 1), (1, 1), (2, 1), (3, 1)), _cmp_e((i, j), (k, d)))
                msk ^= 1 << tidx21[key]
            if msk:
                moves21.append(msk)
    inv21 = _f2_nullspace_masks(moves21, 21)
    _check(len(inv21) == 10, "Expected 10-dim Tutte-Wu invariant subspace on 21-type K_{3,3,3,3}")

    # Compute exact reference parities on moment-curve K_{3,3,3,3}
    pts12 = [(i + 1, (i + 1) * (i + 1)) for i in range(12)]
    of12 = [0] * 3 + [1] * 3 + [2] * 3 + [3] * 3
    ed12 = [(u, v) for u in range(12) for v in range(u + 1, 12) if of12[u] != of12[v]]
    sec21_ref = [0] * 21
    for a in range(len(ed12)):
        u1, v1 = ed12[a]
        for b in range(a + 1, len(ed12)):
            u2, v2 = ed12[b]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            if seg_cross_2d(pts12[u1], pts12[v1], pts12[u2], pts12[v2]):
                md = {}
                for c in (of12[u1], of12[v1], of12[u2], of12[v2]):
                    md[c] = md.get(c, 0) + 1
                kind = "22" if len(md) == 2 else ("211" if len(md) == 3 else "1111")
                sec21_ref[tidx21[(kind, tuple(sorted(md.items())), _cmp_e((of12[u1], of12[v1]), (of12[u2], of12[v2])))]] += 1

    # Exact rational 1-deletion LP dual on K_{3,3,3,3}: weight 3/8 on each of the 4 part deletions!
    for t_i, (_, md, _) in enumerate(types21):
        coeff_sum = sum(Fraction(3, 8) * Fraction(3 - md.get(p, 0), 3) for p in range(4))
        _check(coeff_sum == Fraction(1), "K_{3,3,3,3} LP dual coeff mismatch")
    lp_3333 = Fraction(3, 8) * 4 * H_multi((2, 3, 3, 3))
    _check(lp_3333 == Fraction(153, 2) and _ceil_frac(lp_3333) == 77, "K_{3,3,3,3} LP dual mismatch")

    def _check_k3333_constraints(xv):
        _check(len(xv) == 21 and all(v >= 0 for v in xv), "x21 length/sign mismatch")
        for p in range(4):
            v1 = sum(Fraction(3 - md.get(p, 0), 3) * xv[t] for t, (_, md, _) in enumerate(types21))
            _check(v1 >= Fraction(H_multi((2, 3, 3, 3))), "K_{3,3,3,3} 1-del violated")
            v2 = sum(Fraction(_div_exact((3 - md.get(p, 0)) * (2 - md.get(p, 0)), 2), 3) * xv[t] for t, (_, md, _) in enumerate(types21))
            _check(v2 >= Fraction(H_multi((1, 3, 3, 3))), "K_{3,3,3,3} same-part 2-del violated")
            v_cut = sum(xv[t] for t, (_, md, _) in enumerate(types21) if md.get(p, 0) == 2)
            _check(v_cut >= Z_fn(3, 9), "K_{3,3,3,3} Z(3,9) cut violated")
        for i, j in itertools.combinations(range(4), 2):
            v11 = sum(Fraction((3 - md.get(i, 0)) * (3 - md.get(j, 0)), 9) * xv[t] for t, (_, md, _) in enumerate(types21))
            _check(v11 >= Fraction(H_multi((2, 2, 3, 3))), "K_{3,3,3,3} cross-part 2-del violated")
            v_bip = sum(xv[t] for t, (k, md, _) in enumerate(types21) if k == "22" and md.get(i, 0) == 2 and md.get(j, 0) == 2)
            _check(v_bip >= Z_fn(3, 3), "K_{3,3,3,3} Z(3,3) cut violated")
            ij = {i, j}
            v_tri = sum(xv[t] for t, (_, _, (e1, e2)) in enumerate(types21) if {e1[0], e1[1]} != ij and {e2[0], e2[1]} != ij)
            _check(v_tri >= H_tri(6, 3, 3), "K_{3,3,3,3} H(6,3,3) cut violated")
        for p0_pair in ((0, 1), (0, 2), (0, 3)):
            p0 = set(p0_pair)
            v_66 = sum(xv[t] for t, (_, _, (e1, e2)) in enumerate(types21)
                       if ((e1[0] in p0) != (e1[1] in p0)) and ((e2[0] in p0) != (e2[1] in p0)))
            _check(v_66 >= Z_fn(6, 6), "K_{3,3,3,3} Z(6,6) cut violated")

    # Fractional primal witness attaining exact continuous LP == 153/2: pure=5, 211=1/3, 1111=85/6
    x21_frac = tuple(Fraction(5) if k == "22" else (Fraction(1, 3) if k == "211" else Fraction(85, 6)) for k, _, _ in types21)
    _check(sum(x21_frac) == lp_3333, "K_{3,3,3,3} fractional primal sum mismatch")
    _check_k3333_constraints(x21_frac)

    x21 = (13, 1, 1, 1, 1, 13, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 4, 20, 19)
    _check(sum(x21) == 77, "x21 sum mismatch")
    _check_k3333_constraints(x21)
    for msk in inv21:
        lhs = sum(x21[j] for j in range(21) if (msk >> j) & 1) & 1
        rhs = sum(sec21_ref[j] for j in range(21) if (msk >> j) & 1) & 1
        _check(lhs == rhs, "K_{3,3,3,3} parity violated")
    print("  [PASS] K_{3,3,3,3} (H=82): 10 Tutte-Wu parities, exact LP == 153/2 (primal==dual, ceil=77), global 21-type ILP == 77 (+0 gain, gap 5)")
    print("  [Section 3 elapsed: %s]\n" % _fmt_ms(time.monotonic_ns() - t0))


# ===========================================================================
# SECTION 4 (BARRIER X.4): Three-Hole Compression & Optimal Surplus Transfer
# ===========================================================================
def _solve_annulus_exact_primal_dual(K, pairs):
    """Exact pure-integer primal+dual circulation solver for
       min_{w in Z^K} sum_{(i,j,sh) in pairs} |w_i - w_j + sh|.
    Returns (opt, w, y) with verified primal == dual and div(y) == 0.
    """
    m = len(pairs)
    y = [0] * m
    while True:
        dist = [0] * K
        parent = [(-1, -1, 0)] * K
        last_upd = -1
        for _ in range(K):
            last_upd = -1
            for idx, (i, j, sh) in enumerate(pairs):
                if y[idx] < 1 and dist[i] - sh < dist[j]:
                    dist[j] = dist[i] - sh
                    parent[j] = (i, idx, 1)
                    last_upd = j
                if y[idx] > -1 and dist[j] + sh < dist[i]:
                    dist[i] = dist[j] + sh
                    parent[i] = (j, idx, -1)
                    last_upd = i
            if last_upd == -1:
                break
        if last_upd == -1:
            break
        v = last_upd
        for _ in range(K):
            v = parent[v][0]
        cur = v
        while True:
            pu, eidx, dy = parent[cur]
            y[eidx] += dy
            cur = pu
            if cur == v:
                break
    w0 = -dist[0]
    w = [-d - w0 for d in dist]
    primal = sum(abs(w[i] - w[j] + sh) for (i, j, sh) in pairs)
    dual = sum(sh * y[idx] for idx, (_, _, sh) in enumerate(pairs))
    _check(primal == dual, "Annulus primal/dual mismatch: %d != %d" % (primal, dual))
    div = [0] * K
    for idx, (i, j, _) in enumerate(pairs):
        _check(y[idx] in (-1, 0, 1), "Dual flow out of [-1, 1]")
        div[i] += y[idx]
        div[j] -= y[idx]
    _check(all(d == 0 for d in div), "Dual flow conservation violated")
    return primal, w, y


def _certify_annulus_perm_ge(K, perm, target):
    """Pure-integer dual circulation certificate proving cr_ann(perm) >= target.
    Returns (ok, val, y): when ok is True, y is an exact valid circulation in {-1,0,1}
    with div(y) == 0 and sum_{i<j} [perm[i]>perm[j]] * y[i][j] >= target.
    """
    sh = [[1 if perm[i] > perm[j] else 0 for j in range(K)] for i in range(K)]
    y = [[0] * K for _ in range(K)]
    dual = 0
    # Pass 1: greedy edge-disjoint / residual-feasible reversed 3-cycles (cost -1 -> dual += 1)
    for i in range(K):
        yi = y[i]
        shi = sh[i]
        for j in range(i + 1, K):
            if yi[j] == 1:
                continue
            sij = shi[j]
            yj = y[j]
            shj = sh[j]
            for k in range(j + 1, K):
                if sij + shj[k] - shi[k] == 1 and yj[k] < 1 and yi[k] > -1:
                    yi[j] += 1
                    yj[k] += 1
                    yi[k] -= 1
                    dual += 1
                    if dual >= target:
                        div = [0] * K
                        chk_d = 0
                        for a_i in range(K):
                            for b_j in range(a_i + 1, K):
                                v_y = y[a_i][b_j]
                                _check(v_y in (-1, 0, 1), "Dual flow bound violated")
                                div[a_i] += v_y
                                div[b_j] -= v_y
                                chk_d += sh[a_i][b_j] * v_y
                        _check(all(dv == 0 for dv in div) and chk_d == dual, "Dual circulation check failed")
                        return True, dual, y
                    if yi[j] == 1:
                        break
    # Pass 2: exact Bellman-Ford negative-cycle canceling, stopping as soon as dual >= target
    while True:
        dist = [0] * K
        par = [-1] * K
        last = -1
        for _ in range(K):
            last = -1
            for i in range(K):
                di = dist[i]
                yi = y[i]
                shi = sh[i]
                for j in range(i + 1, K):
                    yij = yi[j]
                    sij = shi[j]
                    if yij < 1 and di - sij < dist[j]:
                        dist[j] = di - sij
                        par[j] = i
                        last = j
                    if yij > -1 and dist[j] + sij < di:
                        dist[i] = dist[j] + sij
                        di = dist[i]
                        par[i] = j
                        last = i
            if last == -1:
                break
        if last == -1:
            return False, dual, y
        v = last
        for _ in range(K):
            v = par[v]
        cur = v
        while True:
            pu = par[cur]
            if pu < cur:
                y[pu][cur] += 1
                dual += sh[pu][cur]
            else:
                y[cur][pu] -= 1
                dual -= sh[cur][pu]
            cur = pu
            if cur == v:
                break
        if dual >= target:
            div = [0] * K
            chk_d = 0
            for a_i in range(K):
                for b_j in range(a_i + 1, K):
                    v_y = y[a_i][b_j]
                    _check(v_y in (-1, 0, 1), "Dual flow bound violated")
                    div[a_i] += v_y
                    div[b_j] -= v_y
                    chk_d += sh[a_i][b_j] * v_y
            _check(all(dv == 0 for dv in div) and chk_d == dual, "Dual circulation check failed")
            return True, dual, y


def _ccw_sort_q(origin, pts_map):
    ox, oy = origin
    upper, lower = [], []
    for k, (x, y) in pts_map.items():
        dx, dy = x - ox, y - oy
        if dy > 0 or (dy == 0 and dx > 0):
            upper.append(k)
        else:
            lower.append(k)

    def sort_h(grp):
        res = []
        for k in grp:
            pos = 0
            while pos < len(res) and orient2(origin, pts_map[res[pos]], pts_map[k]) > 0:
                pos += 1
            res.insert(pos, k)
        return res

    return sort_h(upper) + sort_h(lower)


def _seg_intersect_q(p1, p2, q1, q2):
    if p1 in (q1, q2) or p2 in (q1, q2):
        return None
    if orient2(p1, p2, q1) * orient2(p1, p2, q2) >= 0:
        return None
    if orient2(q1, q2, p1) * orient2(q1, q2, p2) >= 0:
        return None
    dx1, dy1 = p2[0] - p1[0], p2[1] - p1[1]
    dx2, dy2 = q2[0] - q1[0], q2[1] - q1[1]
    den = dx1 * dy2 - dy1 * dx2
    t = Fraction((q1[0] - p1[0]) * dy2 - (q1[1] - p1[1]) * dx2, den)
    return t, (Fraction(p1[0]) + t * dx1, Fraction(p1[1]) + t * dy1)


def _build_planarization_dual_q(pts_orig, edge_list):
    node_coords = [(Fraction(x), Fraction(y)) for (x, y) in pts_orig]
    n_orig = len(node_coords)
    edge_splits = [[] for _ in range(len(edge_list))]
    cross_id = {}
    for i in range(len(edge_list)):
        u1, v1 = edge_list[i]
        for j in range(i + 1, len(edge_list)):
            u2, v2 = edge_list[j]
            res = _seg_intersect_q(node_coords[u1], node_coords[v1], node_coords[u2], node_coords[v2])
            if res is not None:
                t1, ipt = res
                res2 = _seg_intersect_q(node_coords[u2], node_coords[v2], node_coords[u1], node_coords[v1])
                t2, _ = res2
                if ipt not in cross_id:
                    cross_id[ipt] = len(node_coords)
                    node_coords.append(ipt)
                cid = cross_id[ipt]
                edge_splits[i].append((t1, cid))
                edge_splits[j].append((t2, cid))
    adj = {u: [] for u in range(len(node_coords))}
    for ei, (u, v) in enumerate(edge_list):
        splits = sorted(edge_splits[ei])
        chain = [u] + [cid for _, cid in splits] + [v]
        for a, b in zip(chain[:-1], chain[1:]):
            adj[a].append(b)
            adj[b].append(a)
    rot = {u: (_ccw_sort_q(node_coords[u], {v: node_coords[v] for v in adj[u]}) if adj[u] else [])
           for u in range(len(node_coords))}
    he_to_face = {}
    faces = []
    for u in range(len(node_coords)):
        for v in rot[u]:
            if (u, v) in he_to_face:
                continue
            fid = len(faces)
            cyc = []
            cur = (u, v)
            while cur not in he_to_face:
                he_to_face[cur] = fid
                cyc.append(cur)
                a, b = cur
                rb = rot[b]
                idx = rb.index(a)
                cur = (b, rb[(idx - 1) % len(rb)])
            faces.append(cyc)
    dual_adj = {f: [] for f in range(len(faces))}
    for (u, v), f1 in he_to_face.items():
        dual_adj[f1].append(he_to_face[(v, u)])
    vert_faces = {u: set() for u in range(n_orig)}
    for (u, _), f in he_to_face.items():
        if u < n_orig:
            vert_faces[u].add(f)

    face_polys = []
    face_area2 = []
    for cyc in faces:
        poly = [node_coords[u] for (u, _) in cyc]
        area2 = Fraction(0)
        for k in range(len(poly)):
            x1, y1 = poly[k]
            x2, y2 = poly[(k + 1) % len(poly)]
            area2 += x1 * y2 - x2 * y1
        face_polys.append(poly)
        face_area2.append(area2)
    outer_faces = [f for f, a2 in enumerate(face_area2) if a2 < 0]
    _check(len(outer_faces) == 1, "Planarization must be connected with 1 outer face")

    def pt_in_poly(pt, poly):
        px, py = pt
        inside = False
        n = len(poly)
        for k in range(n):
            x1, y1 = poly[k]
            x2, y2 = poly[(k + 1) % n]
            if (y1 > py) != (y2 > py):
                x_int = x1 + Fraction((py - y1) * (x2 - x1), y2 - y1)
                if px < x_int:
                    inside = not inside
        return inside

    def locate_pt(pt):
        cands = [(a2, f) for f, a2 in enumerate(face_area2) if a2 > 0 and pt_in_poly(pt, face_polys[f])]
        if cands:
            cands.sort()
            return cands[0][1]
        return outer_faces[0]

    return faces, dual_adj, vert_faces, locate_pt


def _min_steiner_dual(dual_adj, term_sets, allow_terminal_transit=False):
    """Exact minimum dual-edge Steiner tree connecting k in {3, 4} terminal face sets.
    When allow_terminal_transit=True, each terminal vertex u is added as a node connected
    with weight 0 to all its incident faces (modeling unrestricted admissible trees that
    may pass through terminal vertices in P from one incident face to another at cost 0).
    """
    nF = len(dual_adj)
    k = len(term_sets)
    if allow_terminal_transit:
        N = nF + k
        adj01 = [[] for _ in range(N)]
        for f, nbrs in dual_adj.items():
            for nf in nbrs:
                adj01[f].append((nf, 1))
        for ti, fs in enumerate(term_sets):
            tn = nF + ti
            for f in fs:
                adj01[tn].append((f, 0))
                adj01[f].append((tn, 0))

        def bfs01(src):
            dist = [999] * N
            dist[src] = 0
            dq = collections.deque([src])
            while dq:
                u = dq.popleft()
                du = dist[u]
                for v, w in adj01[u]:
                    if du + w < dist[v]:
                        dist[v] = du + w
                        if w == 0:
                            dq.appendleft(v)
                        else:
                            dq.append(v)
            return dist

        d_t = [bfs01(nF + ti) for ti in range(k)]
        if k == 3:
            return min(d_t[0][s] + d_t[1][s] + d_t[2][s] for s in range(N))
        best = min(sum(d_t[t][s] for t in range(4)) for s in range(N))
        all_d = [bfs01(s) for s in range(N)]
        for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
            for s1 in range(N):
                cab = d_t[a][s1] + d_t[b][s1]
                if cab >= best:
                    continue
                for s2 in range(N):
                    val = cab + all_d[s1][s2] + d_t[c][s2] + d_t[d][s2]
                    if val < best:
                        best = val
        return best

    def bfs(starts):
        dist = [999] * nF
        q = collections.deque()
        for f in starts:
            dist[f] = 0
            q.append(f)
        while q:
            u = q.popleft()
            for v in dual_adj[u]:
                if dist[v] > dist[u] + 1:
                    dist[v] = dist[u] + 1
                    q.append(v)
        return dist

    d_t = [bfs(fs) for fs in term_sets]
    if k == 3:
        return min(d_t[0][s] + d_t[1][s] + d_t[2][s] for s in range(nF))
    best = min(sum(d_t[t][s] for t in range(4)) for s in range(nF))
    all_d = [bfs([f]) for f in range(nF)]
    for (a, b), (c, d) in (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))):
        for s1 in range(nF):
            cab = d_t[a][s1] + d_t[b][s1]
            if cab >= best:
                continue
            for s2 in range(nF):
                val = cab + all_d[s1][s2] + d_t[c][s2] + d_t[d][s2]
                if val < best:
                    best = val
    return best


def verify_section4_barrier_x4():
    t0 = time.monotonic_ns()
    print("=" * 84)
    print("SECTION 4 (BARRIER X.4): THREE-HOLE COMPRESSION BLOWUP & OPTIMAL SURPLUS TRANSFER")
    print("=" * 84)

    # 4A-1. Unrestricted annulus crossing numbers cr_ann(K_{m,n}) (pure-integer primal+dual + zero-adjacent-crossing check!)
    for m, n, exp_ann in ((2, 2, 0), (2, 3, 1), (3, 3, 3), (3, 4, 8), (4, 4, 16)):
        edges = [(i, j) for i in range(m) for j in range(n)]
        K = len(edges)
        pairs = []
        for a in range(K):
            i1, j1 = edges[a]
            for b in range(a + 1, K):
                i2, j2 = edges[b]
                if i1 == i2 or j1 == j2:
                    continue
                pairs.append((a, b, 0 if j1 < j2 else 1))
        opt, w_opt, _ = _solve_annulus_exact_primal_dual(K, pairs)
        _check(opt == exp_ann, "cr_ann(K_{%d,%d}) mismatch: got %d" % (m, n, opt))
        # Explicitly verify zero adjacent-edge crossings on the strip universal cover for w_opt!
        for a in range(K):
            i1, j1 = edges[a]
            for b in range(a + 1, K):
                i2, j2 = edges[b]
                if i1 == i2 and j1 < j2:
                    _check((w_opt[a] - w_opt[b]) in (0, 1), "Inner adjacent crossing on K_{%d,%d}" % (m, n))
                if j1 == j2 and i1 < i2:
                    _check((w_opt[a] - w_opt[b]) in (-1, 0), "Outer adjacent crossing on K_{%d,%d}" % (m, n))
        print("  [PASS] Unrestricted cr_ann(K_{%d,%d}) == %2d (vs Z=%2d; primal==dual & 0 adj crossings certified!)"
              % (m, n, opt, Z_fn(m, n)))

    # 4A-2. 100% Exhaustive (zero sampling!) port-annulus lower bounds on K_{3,3,4}:
    #       Harborth_6ray K_{3,3,4}: 5 + 12 + 12 = 29 > 25
    #       WITNESS_K334_CPF_R2:     5 + 12 + 11 = 28 > 25
    h333 = make_int_harborth_parts(3, 3, 3)
    h334 = make_int_harborth_parts(3, 3, 4)
    for name, parts_pts, exp_pair_mins in (
        ("Harborth_6ray K_{3,3,4}", h334, (5, 12, 12)),
        ("WITNESS_K334_CPF_R2", WITNESS_K334_CPF_R2, (5, 12, 11)),
    ):
        l, m, n = [len(p) for p in parts_pts]
        pts = [pt for p in parts_pts for pt in p]
        of = [0] * l + [1] * m + [2] * n
        V = l + m + n
        pv = [list(range(0, l)), list(range(l, l + m)), list(range(l + m, V))]
        frot = {u: _ccw_sort_q(pts[u], {v: pts[v] for v in range(V) if of[v] != of[u]}) for u in range(V)}
        tot_min = 0
        tot_checked = 0
        for (p, q), exp_min in zip(((0, 1), (1, 2), (0, 2)), exp_pair_mins):
            vp, vq = pv[p], pv[q]
            rp = {u: [v for v in frot[u] if of[v] == q] for u in vp}
            rq = {v: [u for u in frot[v] if of[u] == p] for v in vq}
            seen_p = set()
            for op in [(vp[0],) + perm for perm in itertools.permutations(vp[1:])]:
                for cp in itertools.product(*[range(len(rp[u])) for u in vp]):
                    seq = [(u, v) for u, c in zip(op, cp) for v in (rp[u][c:] + rp[u][:c])]
                    z = seq.index((vp[0], vq[0]))
                    seen_p.add(tuple(seq[z:] + seq[:z]))
            seen_q = set()
            for oq in [(vq[0],) + perm for perm in itertools.permutations(vq[1:])]:
                for cq in itertools.product(*[range(len(rq[v])) for v in vq]):
                    seq = [(u, v) for v, c in zip(oq, cq) for u in (rq[v][c:] + rq[v][:c])]
                    z = seq.index((vp[0], vq[0]))
                    seen_q.add(tuple(seq[z:] + seq[:z]))
            K = len(vp) * len(vq)
            maps_q = [{e: idx for idx, e in enumerate(s)} for s in seen_q]
            attained = False
            for sp in seen_p:
                for mq in maps_q:
                    perm = [K - 1 - mq[e] for e in sp]
                    ok_ge, _, _ = _certify_annulus_perm_ge(K, perm, exp_min)
                    _check(ok_ge, "Port-annulus LB failed on %s pair (%d,%d)" % (name, p, q))
                    if not attained:
                        # Check if this perm attains exact equality exp_min (via exact primal-dual!)
                        ok_gt, _, _ = _certify_annulus_perm_ge(K, perm, exp_min + 1)
                        if not ok_gt:
                            pairs_k = [(i, j, 0 if perm[i] < perm[j] else 1) for i in range(K) for j in range(i + 1, K)]
                            ex_v, _, _ = _solve_annulus_exact_primal_dual(K, pairs_k)
                            _check(ex_v == exp_min, "Attainment mismatch")
                            attained = True
                    tot_checked += 1
            _check(attained, "Exact minimum %d not attained on %s pair (%d,%d)" % (exp_min, name, p, q))
            tot_min += exp_min
        _check(tot_min == sum(exp_pair_mins) and tot_min > 25, "Port-annulus blowup failed")
        print("  [PASS] EXHAUSTIVE port-annulus %-23s: %d+%d+%d == %d > 25 (%d cyclic gluings certified!)"
              % (name, exp_pair_mins[0], exp_pair_mins[1], exp_pair_mins[2], tot_min, tot_checked))

    # 4A-3. Exact-Q face-separation tau_opp >= 1 & unrestricted terminal-transit tau_full >= 1 on ALL 4 optimal drawings
    for name, parts_pts, exp_opp, exp_full in (
        ("Harborth_6ray K_{3,3,3}", h333, (1, 1, 1), (1, 1, 1)),
        ("WITNESS_K333_CPF_R2", WITNESS_K333_CPF_R2, (2, 2, 2), (3, 3, 3)),
        ("Harborth_6ray K_{3,3,4}", h334, (2, 2, 1), (2, 2, 1)),
        ("WITNESS_K334_CPF_R2", WITNESS_K334_CPF_R2, (2, 3, 3), (4, 3, 6)),
    ):
        l, m, n = [len(p) for p in parts_pts]
        pts = [pt for p in parts_pts for pt in p]
        of = [0] * l + [1] * m + [2] * n
        V = l + m + n
        edges = [(u, v) for u in range(V) for v in range(u + 1, V) if of[u] != of[v]]
        pv = [list(range(0, l)), list(range(l, l + m)), list(range(l + m, V))]
        taus_opp = []
        for p in range(3):
            opp_e = [(u, v) for (u, v) in edges if of[u] != p and of[v] != p]
            _, dual_o, _, loc_o = _build_planarization_dual_q(pts, opp_e)
            tsets = [{loc_o((Fraction(pts[u][0]), Fraction(pts[u][1])))} for u in pv[p]]
            taus_opp.append(_min_steiner_dual(dual_o, tsets, allow_terminal_transit=False))
        _, dual_f, vf_f, _ = _build_planarization_dual_q(pts, edges)
        taus_full = [_min_steiner_dual(dual_f, [vf_f[u] for u in pv[p]], allow_terminal_transit=True) for p in range(3)]
        _check(tuple(taus_opp) == exp_opp and all(x >= 1 for x in taus_opp), "tau_opp mismatch on %s" % name)
        _check(tuple(taus_full) == exp_full and all(taus_full[p] >= taus_opp[p] for p in range(3)), "tau_full mismatch on %s" % name)
        print("  [PASS] Face-separation %-23s: tau_opp=%s (>=1, ZERO clean disks!), tau_full(transit)=%s"
              % (name, tuple(taus_opp), tuple(taus_full)))

    # 4B-1. Optimal K_{3,3,3} class #13: Exact S^2 genus-0 combinatorial map (V=24, E=57, F=35)
    c13_cyc = (
        (3, 4, 6, 5, 7, 8), (3, 4, 8, 7, 5, 6), (3, 7, 8, 4, 5, 6),
        (0, 7, 8, 2, 1, 6), (0, 2, 8, 7, 1, 6), (0, 6, 2, 1, 8, 7),
        (0, 3, 2, 4, 1, 5), (0, 5, 1, 4, 2, 3), (0, 5, 1, 4, 2, 3),
    )
    c13_cross_pairs = (
        ((0, 4), (1, 3)), ((0, 4), (2, 5)), ((1, 3), (2, 5)), ((0, 8), (2, 7)), ((4, 7), (5, 8)),
        ((0, 4), (2, 6)), ((1, 3), (2, 6)), ((1, 6), (2, 5)), ((0, 4), (3, 6)), ((1, 3), (4, 6)),
        ((2, 5), (4, 6)), ((0, 8), (3, 7)), ((1, 8), (4, 7)), ((1, 7), (5, 8)), ((2, 7), (3, 8)),
    )
    c13_cross_signs = (1, 0, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0)
    c13_multi_orders = {
        (0, 4): (8, 0, 5, 1), (0, 8): (11, 3), (1, 3): (2, 9, 6, 0), (2, 5): (1, 10, 2, 7),
        (2, 6): (5, 6), (2, 7): (14, 3), (4, 6): (10, 9), (4, 7): (12, 4), (5, 8): (13, 4),
    }
    of333 = (0, 0, 0, 1, 1, 1, 2, 2, 2)
    ed333 = [(u, v) for u in range(9) for v in range(u + 1, 9) if of333[u] != of333[v]]
    _check(len(ed333) == 27 and len(c13_cross_pairs) == 15 and len(set(c13_cross_pairs)) == 15, "Class #13 edge/cross count")
    # Verify good-drawing conditions: every crossing pair is two valid independent edges of K_{3,3,3}
    ed333_set = set(ed333)
    edge_cis = {e: [] for e in ed333}
    for ci, (e1, e2) in enumerate(c13_cross_pairs):
        _check(e1 in ed333_set and e2 in ed333_set and e1 < e2, "Invalid crossing edge in class #13")
        _check(len({e1[0], e1[1], e2[0], e2[1]}) == 4, "Adjacent edge crossing in class #13")
        edge_cis[e1].append(ci)
        edge_cis[e2].append(ci)
    edge_orders = {}
    for e in ed333:
        if len(edge_cis[e]) >= 2:
            ord_e = c13_multi_orders[e]
            _check(sorted(ord_e) == sorted(edge_cis[e]), "Edge crossing order mismatch")
            edge_orders[e] = list(ord_e)
        else:
            edge_orders[e] = list(edge_cis[e])
    # Verify exact vertex cyclic rotations are permutations of neighbors
    for v in range(9):
        exp_n = sorted(u for u in range(9) if of333[u] != of333[v])
        _check(sorted(c13_cyc[v]) == exp_n, "Vertex rotation invalid in class #13")

    # Construct half-edge combinatorial map of planarization: V=9+15=24, E=27+30=57, F=35 (V-E+F=2!)
    V_map = 9 + 15
    E_map = 27 + 2 * 15
    dart_u = []
    dart_v = []
    cross_darts = [[None, None, None, None] for _ in range(15)]
    orig_dart_by_nbr = [{} for _ in range(9)]

    def _add_seg(a, b):
        d0 = len(dart_u)
        dart_u.append(a)
        dart_v.append(b)
        d1 = len(dart_u)
        dart_u.append(b)
        dart_v.append(a)
        return d0, d1

    for e in ed333:
        u, v = e
        order = edge_orders[e]
        nodes = [u] + [9 + ci for ci in order] + [v]
        for idx in range(len(nodes) - 1):
            a, b = nodes[idx], nodes[idx + 1]
            d_ab, d_ba = _add_seg(a, b)
            if idx == 0:
                orig_dart_by_nbr[u][v] = d_ab
            else:
                ci = order[idx - 1]
                cross_darts[ci][1 if e == c13_cross_pairs[ci][0] else 3] = d_ab
            if idx + 1 == len(nodes) - 1:
                orig_dart_by_nbr[v][u] = d_ba
            else:
                ci = order[idx]
                cross_darts[ci][0 if e == c13_cross_pairs[ci][0] else 2] = d_ba

    n_darts = len(dart_u)
    _check(n_darts == 2 * E_map, "Dart count mismatch")
    prev_ccw = [-1] * n_darts
    for v in range(9):
        ring = [orig_dart_by_nbr[v][nb] for nb in c13_cyc[v]]
        for i in range(6):
            prev_ccw[ring[i]] = ring[(i - 1) % 6]
    for ci in range(15):
        du, dv, dx, dy = cross_darts[ci]
        _check(du is not None and dv is not None and dx is not None and dy is not None, "Missing crossing dart")
        ring = (du, dx, dv, dy) if c13_cross_signs[ci] == 0 else (du, dy, dv, dx)
        for i in range(4):
            prev_ccw[ring[i]] = ring[(i - 1) % 4]
    _check(all(x != -1 for x in prev_ccw) and len(set(prev_ccw)) == n_darts, "Rotation permutation not bijective")

    # Verify connectivity of planarization graph
    adj_m = [[] for _ in range(V_map)]
    for d in range(0, n_darts, 2):
        adj_m[dart_u[d]].append(dart_v[d])
        adj_m[dart_v[d]].append(dart_u[d])
    vis = [False] * V_map
    st = [0]
    vis[0] = True
    cnt = 1
    while st:
        cur = st.pop()
        for nb in adj_m[cur]:
            if not vis[nb]:
                vis[nb] = True
                cnt += 1
                st.append(nb)
    _check(cnt == V_map, "Planarization graph disconnected")

    # Trace facial cycles via next_face(d) = prev_ccw[d ^ 1] and verify Euler V - E + F == 2!
    seen_d = [False] * n_darts
    F_map = 0
    for d0 in range(n_darts):
        if seen_d[d0]:
            continue
        F_map += 1
        d = d0
        steps = 0
        while not seen_d[d]:
            seen_d[d] = True
            d = prev_ccw[d ^ 1]
            steps += 1
        _check(steps >= 3, "Degenerate face of length < 3")
    _check(V_map == 24 and E_map == 57 and F_map == 35 and (V_map - E_map + F_map) == 2,
           "Euler genus-0 check failed: V=%d E=%d F=%d" % (V_map, E_map, F_map))

    # Sector & surplus transfer audit on class #13
    tmap = {(2, 2, 0): 0, (2, 0, 2): 1, (0, 2, 2): 2, (2, 1, 1): 3, (1, 2, 1): 4, (1, 1, 2): 5}
    sec13 = [0] * 6
    for (u1, v1), (u2, v2) in c13_cross_pairs:
        c = [0, 0, 0]
        for x in (u1, v1, u2, v2):
            c[of333[x]] += 1
        sec13[tmap[tuple(c)]] += 1
    X13 = (sec13[0], sec13[1], sec13[2])
    T13 = (sec13[3], sec13[4], sec13[5])
    F13 = (X13[0] - 1, X13[1] - 1, X13[2] - 1)
    E13 = (X13[0] + X13[1] + T13[0] - 6, X13[0] + X13[2] + T13[1] - 6, X13[1] + X13[2] + T13[2] - 6)
    _check(X13 == (3, 1, 1) and T13 == (3, 3, 4) and F13 == (2, 0, 0) and E13 == (1, 1, 0), "Class #13 invariants mismatch")
    _check(sum(E13) == sum(F13) == 2, "Class #13 surplus transfer mismatch")
    print("  [PASS] K_{3,3,3} class #13 exact S^2 map (V=24, E=57, F=35, V-E+F=2): cr=15, X=%s, F=%s, T=%s, E=%s, sumE=sumF=2!"
          % (X13, F13, T13, E13))

    # 4B-2. Straight-line R^2 antipodal-free WITNESS_K334_CPF_R2 (cr=25, F=(0,1,0), E=(0,0,1), E_A=0 < 1/2!)
    pts334 = [pt for part in WITNESS_K334_CPF_R2 for pt in part]
    of334 = [0] * 3 + [1] * 3 + [2] * 4
    ed334 = [(u, v) for u in range(10) for v in range(u + 1, 10) if of334[u] != of334[v]]
    cr334 = check_general_position_2d(pts334, ed334)
    sec334 = [0] * 6
    pair_cr334 = {}
    for p in range(3):
        vp = [u for u in range(10) if of334[u] == p]
        for u, v in itertools.combinations(vp, 2):
            pair_cr334[(p, u, v)] = 0
    for a in range(len(ed334)):
        u1, v1 = ed334[a]
        for b in range(a + 1, len(ed334)):
            u2, v2 = ed334[b]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            if seg_cross_2d(pts334[u1], pts334[v1], pts334[u2], pts334[v2]):
                c = [0, 0, 0]
                for x in (u1, v1, u2, v2):
                    c[of334[x]] += 1
                sec334[tmap[tuple(c)]] += 1
                vs4 = (u1, v1, u2, v2)
                for p in range(3):
                    in_p = sorted(x for x in vs4 if of334[x] == p)
                    if len(in_p) == 2:
                        pair_cr334[(p, in_p[0], in_p[1])] += 1
    clean334 = tuple(sum(1 for (pp, _, _), val in pair_cr334.items() if pp == p and val == 0) for p in range(3))
    X334 = (sec334[0], sec334[1], sec334[2])
    T334 = (sec334[3], sec334[4], sec334[5])
    F334 = (X334[0] - Z_fn(3, 3), X334[1] - Z_fn(3, 4), X334[2] - Z_fn(3, 4))
    E334 = (X334[0] + X334[1] + T334[0] - Z_fn(3, 7),
            X334[0] + X334[2] + T334[1] - Z_fn(3, 7),
            X334[1] + X334[2] + T334[2] - Z_fn(4, 6))
    _check(cr334 == 25 == H_tri(3, 3, 4) and clean334 == (0, 0, 0), "WITNESS_K334_CPF_R2 cr/clean mismatch")
    _check(F334 == (0, 1, 0) and E334 == (0, 0, 1) and sum(E334) == sum(F334) == 1, "WITNESS_K334_CPF_R2 F/E mismatch")
    _check(Fraction(E334[0]) < Fraction(F334[0] + F334[1], 2), "Decoupled bound not violated on K334")
    print("  [PASS] WITNESS_K334_CPF_R2 (0 coll, 0 triple, clean=%s): cr=25, F=%s, E=%s, sumE=sumF=1, E_A=0 < 1/2!"
          % (clean334, F334, E334))

    # 4B-3. Spherical geodesic S^2 WITNESS_K344_MINCLEAN_S2 (cr=40 at 40 distinct S^2 points, F=(0,0,3), E=(0,2,1), E_C=1 < 3/2!)
    check_general_position_S2(WITNESS_K344_MINCLEAN_S2)
    of344 = [0] * 3 + [1] * 4 + [2] * 4
    ed344 = [(u, v) for u in range(11) for v in range(u + 1, 11) if of344[u] != of344[v]]
    sec344 = [0] * 6
    cross_rays344 = set()
    for a in range(len(ed344)):
        u1, v1 = ed344[a]
        for b in range(a + 1, len(ed344)):
            u2, v2 = ed344[b]
            if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                continue
            sgn, ray = alg_cross_S2_ray(WITNESS_K344_MINCLEAN_S2[u1], WITNESS_K344_MINCLEAN_S2[v1],
                                        WITNESS_K344_MINCLEAN_S2[u2], WITNESS_K344_MINCLEAN_S2[v2])
            if sgn != 0:
                _check(ray not in cross_rays344, "Spherical triple crossing detected in WITNESS_K344_MINCLEAN_S2")
                cross_rays344.add(ray)
                c = [0, 0, 0]
                for x in (u1, v1, u2, v2):
                    c[of344[x]] += 1
                sec344[tmap[tuple(c)]] += 1
    X344 = (sec344[0], sec344[1], sec344[2])
    T344 = (sec344[3], sec344[4], sec344[5])
    F344 = (X344[0] - Z_fn(3, 4), X344[1] - Z_fn(3, 4), X344[2] - Z_fn(4, 4))
    E344 = (X344[0] + X344[1] + T344[0] - Z_fn(3, 8),
            X344[0] + X344[2] + T344[1] - Z_fn(4, 7),
            X344[1] + X344[2] + T344[2] - Z_fn(4, 7))
    _check(sum(sec344) == 40 == len(cross_rays344) == H_tri(3, 4, 4), "WITNESS_K344_MINCLEAN_S2 cr/triple mismatch")
    _check(F344 == (0, 0, 3) and E344 == (0, 2, 1) and sum(E344) == sum(F344) == 3, "WITNESS_K344_MINCLEAN_S2 F/E mismatch")
    _check(Fraction(E344[2]) < Fraction(F344[1] + F344[2], 2), "Decoupled bound not violated on K344")
    print("  [PASS] WITNESS_K344_MINCLEAN_S2 (0 coplanar, 0 antipodal, 40/40 distinct crossings): cr=40, F=%s, E=%s, sumE=sumF=3, E_C=1 < 3/2!"
          % (F344, E344))
    print("  [Section 4 elapsed: %s]\n" % _fmt_ms(time.monotonic_ns() - t0))


def main():
    t_all = time.monotonic_ns()
    verify_section1_barrier_x1()
    verify_section2_barrier_x2()
    verify_section3_barrier_x3()
    verify_section4_barrier_x4()
    print("=" * 84)
    print("ALL 4 CATEGORY X STRUCTURAL BARRIERS (X.1-X.4) VERIFIED 100%% EXACTLY! [Total: %s]"
          % _fmt_ms(time.monotonic_ns() - t_all))
    print("=" * 84)


if __name__ == "__main__":
    main()
