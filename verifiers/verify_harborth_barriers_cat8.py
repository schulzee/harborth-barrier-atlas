#!/usr/bin/env python3
"""
Standalone Pure-Stdlib Verifier for Category VIII Harborth Structural Barriers:

  Section 1 -- Odd K_{4,4,2r+1} Exact Rank-1 Continuous Barrier on Raw (D_{8,peel}, a_O)
  Section 2 -- Path A (l = 3 Polynomial Ladder) Exact Witt-Theorem Obstruction over GF(2^16)
  Section 3 -- Path C (All-Odd 9-Block Decoupling & Sector-Local Hankel Charging) Obstructions
  Section 4 -- Unified One-Heavy-Antipodal-Star Q_k Barrier
               (K_{4,5,5} = 136 Axis C on Q_{28}, K_{3,5,6} = 127 Axes C & B on Q_{21} & Q_{28})

Hygiene guarantees:
  - 100% Python stdlib only (no third-party packages, no external binaries).
  - Zero floating-point literals, zero float() calls, zero math imports.
  - Zero '/' (ast.Div) and zero '//' (ast.FloorDiv) operators (uses divmod and Fraction).
  - Zero assert statements (explicit RuntimeError guards).
  - Zero temporary-directory writes and zero local filesystem dependencies.
  - Runs cleanly under: python3 -B -O -W error verifiers/verify_harborth_barriers_cat8.py
"""
from collections import deque
from fractions import Fraction
import itertools
import time


# ============================================================================
# 0. EXACT ARITHMETIC, COMBINATORIAL FORMULAS, AND GF(2^16) KERNEL
# ============================================================================
def _fail(msg):
    raise RuntimeError("VERIFICATION FAILED: " + msg)


def _div_exact(a, b):
    if b == 0:
        _fail("division by zero")
    q, r = divmod(a, b)
    if r != 0:
        _fail("inexact integer division")
    return q


def _floor_div(a, b):
    if b == 0:
        _fail("division by zero")
    q, _ = divmod(a, b)
    return q


def _ceil_div(a, b):
    if b <= 0:
        _fail("non-positive divisor in ceil_div")
    q, r = divmod(a, b)
    return q if r == 0 else q + 1


def _popcount(x):
    return bin(x).count("1")


def z_fn(k):
    return _floor_div(k, 2) * _floor_div(k - 1, 2)


def Z_fn(a, b):
    return z_fn(a) * z_fn(b)


def H_fn(l, m, n):
    return (
        Z_fn(l, m)
        + Z_fn(l, n)
        + Z_fn(m, n)
        + z_fn(l) * _floor_div(m * n, 2)
        + z_fn(m) * _floor_div(l * n, 2)
        + z_fn(n) * _floor_div(l * m, 2)
    )


def sector_harborth(l, m, n):
    return (
        Z_fn(l, m),
        Z_fn(l, n),
        Z_fn(m, n),
        z_fn(l) * _floor_div(m * n, 2),
        z_fn(m) * _floor_div(l * n, 2),
        z_fn(n) * _floor_div(l * m, 2),
    )


def fmt_ms(t_start_ns):
    elapsed_ms = _floor_div(time.monotonic_ns() - t_start_ns, 1000000)
    sec, rem = divmod(elapsed_ms, 1000)
    return "%d.%03ds" % (sec, rem)


# Exact GF(2^16) via primitive polynomial x^16 + x^12 + x^3 + x + 1 (0x1100B)
GF16_POLY = 0x1100B
GF16_ORDER = 65535


def _build_gf16_tables():
    exp = [0] * (2 * GF16_ORDER)
    log = [0] * 65536
    x = 1
    seen = set()
    for i in range(GF16_ORDER):
        if x in seen:
            _fail("GF(2^16) polynomial is not primitive")
        seen.add(x)
        exp[i] = x
        exp[i + GF16_ORDER] = x
        log[x] = i
        x <<= 1
        if x & 0x10000:
            x ^= GF16_POLY
    if x != 1:
        _fail("GF(2^16) generator did not return to 1 at 65535")
    for d in (3, 5, 17, 257):
        if exp[_div_exact(GF16_ORDER, d)] == 1:
            _fail("GF(2^16) generator has proper sub-order")
    return exp, log


GF16_EXP, GF16_LOG = _build_gf16_tables()


def gf16_mul(a, b):
    if a == 0 or b == 0:
        return 0
    return GF16_EXP[GF16_LOG[a] + GF16_LOG[b]]


def gf16_inv(a):
    if a == 0:
        _fail("GF(2^16) inversion of zero")
    return GF16_EXP[GF16_ORDER - GF16_LOG[a]]


def gf16_pow(a, e):
    if e < 0:
        return gf16_pow(gf16_inv(a), -e)
    if e == 0:
        return 1
    if a == 0:
        return 0
    _, rem = divmod(GF16_LOG[a] * e, GF16_ORDER)
    return GF16_EXP[rem]


def gf16_sqrt(a):
    if a == 0:
        return 0
    return gf16_pow(a, 1 << 15)


def lagrange_gf16(nodes):
    n = len(nodes)
    out = []
    for i in range(n):
        prod = 1
        xi = nodes[i]
        for j in range(n):
            if j != i:
                diff = xi ^ nodes[j]
                if diff == 0:
                    _fail("duplicate GF(2^16) node")
                prod = gf16_mul(prod, diff)
        out.append(gf16_inv(prod))
    return out


def gf16_rank(rows, ncols=None):
    if not rows:
        return 0
    if ncols is None:
        ncols = len(rows[0])
    pivots = {}
    for row_in in rows:
        r = list(row_in)
        for c in range(ncols):
            v = r[c]
            if v == 0:
                continue
            piv = pivots.get(c)
            if piv is not None:
                lv = GF16_LOG[v]
                for j in range(c, ncols):
                    pj = piv[j]
                    if pj:
                        r[j] ^= GF16_EXP[lv + GF16_LOG[pj]]
            else:
                li = GF16_LOG[GF16_EXP[GF16_ORDER - GF16_LOG[v]]]
                for j in range(c, ncols):
                    rj = r[j]
                    if rj:
                        r[j] = GF16_EXP[li + GF16_LOG[rj]]
                pivots[c] = r
                break
    return len(pivots)


def gf16_nullspace_basis(rows, ncols):
    pivots = {}
    for row_in in rows:
        r = list(row_in)
        for c in range(ncols):
            v = r[c]
            if v == 0:
                continue
            piv = pivots.get(c)
            if piv is not None:
                lv = GF16_LOG[v]
                for j in range(c, ncols):
                    pj = piv[j]
                    if pj:
                        r[j] ^= GF16_EXP[lv + GF16_LOG[pj]]
            else:
                li = GF16_LOG[GF16_EXP[GF16_ORDER - GF16_LOG[v]]]
                for j in range(c, ncols):
                    rj = r[j]
                    if rj:
                        r[j] = GF16_EXP[li + GF16_LOG[rj]]
                pivots[c] = r
                break
    piv_cols = sorted(pivots.keys())
    for idx in range(len(piv_cols) - 1, -1, -1):
        pc = piv_cols[idx]
        prow = pivots[pc]
        for jdx in range(idx):
            c2 = piv_cols[jdx]
            r2 = pivots[c2]
            v = r2[pc]
            if v:
                lv = GF16_LOG[v]
                for j in range(pc, ncols):
                    pj = prow[j]
                    if pj:
                        r2[j] ^= GF16_EXP[lv + GF16_LOG[pj]]
    piv_set = set(piv_cols)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for pc in piv_cols:
            vec[pc] = pivots[pc][fc]
        basis.append(vec)
    return basis


# ============================================================================
# SECTION 1: ODD K_{4,4,2r+1} EXACT RANK-1 CONTINUOUS BARRIER ON (D_{8,peel}, a_O)
# ============================================================================
CYC4 = (
    (0, 1, 2, 3),
    (0, 1, 3, 2),
    (0, 2, 1, 3),
    (0, 2, 3, 1),
    (0, 3, 1, 2),
    (0, 3, 2, 1),
)
PAIRS4 = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def _ori_with_v(cyc4_id, slot, x, y):
    c = CYC4[cyc4_id]
    px = py = 0
    for i in range(4):
        v = c[(slot + i) & 3]
        if v == x:
            px = i
        if v == y:
            py = i
    return 1 if px < py else 0


def _compute_a_core_on_perms(rA, rB, x_mask, perm_list):
    """Exact minimum core-star crossing cost a_O(pi) on K_{4,4} core (rA, rB, x_mask)."""
    oa_tab = [[0] * 4 for _ in range(4)]
    ob_tab = [[0] * 4 for _ in range(4)]
    for a in range(4):
        for s in range(4):
            m = 0
            for p, (b1, b2) in enumerate(PAIRS4):
                if _ori_with_v(rA[a], s, b1, b2):
                    m |= 1 << p
            oa_tab[a][s] = m
    for b in range(4):
        for s in range(4):
            m = 0
            for p, (a1, a2) in enumerate(PAIRS4):
                if _ori_with_v(rB[b], s, a1, a2):
                    m |= 1 << p
            ob_tab[b][s] = m

    sigA_map = {}
    full36 = (1 << 36) - 1
    for s0 in range(4):
        oa0 = oa_tab[0][s0]
        for s1 in range(4):
            oa1 = oa_tab[1][s1]
            for s2 in range(4):
                oa2 = oa_tab[2][s2]
                for s3 in range(4):
                    oa3 = oa_tab[3][s3]
                    oa = (oa0, oa1, oa2, oa3)
                    oA24 = oa0 | (oa1 << 6) | (oa2 << 12) | (oa3 << 18)
                    sig = 0
                    for pA, (a1, a2) in enumerate(PAIRS4):
                        sig |= (oa[a1] ^ oa[a2]) << (pA * 6)
                    sig ^= x_mask ^ full36
                    sigA_map.setdefault(sig, []).append(oA24)

    sB_list = []
    for s0 in range(4):
        ob0 = ob_tab[0][s0]
        for s1 in range(4):
            ob1 = ob_tab[1][s1]
            for s2 in range(4):
                ob2 = ob_tab[2][s2]
                for s3 in range(4):
                    ob3 = ob_tab[3][s3]
                    ob = (ob0, ob1, ob2, ob3)
                    oB24 = ob0 | (ob1 << 6) | (ob2 << 12) | (ob3 << 18)
                    sig = 0
                    for pA in range(6):
                        bb = 0
                        for pB, (b1, b2) in enumerate(PAIRS4):
                            if ((ob[b1] >> pA) ^ (ob[b2] >> pA)) & 1:
                                bb |= 1 << pB
                        sig |= bb << (pA * 6)
                    sB_list.append((sig, oB24))

    mask24 = (1 << 24) - 1
    out = []
    for perm in perm_list:
        pm = [0] * 8
        for k, v in enumerate(perm):
            pm[v] = k
        vA = 0
        for a in range(4):
            for pr, (b1, b2) in enumerate(PAIRS4):
                if ((pm[4 + b1] - pm[a]) & 7) < ((pm[4 + b2] - pm[a]) & 7):
                    vA |= 1 << (a * 6 + pr)
        vB = 0
        ovb = [0] * 4
        for b in range(4):
            mb = 0
            for pr, (a1, a2) in enumerate(PAIRS4):
                if ((pm[a1] - pm[4 + b]) & 7) < ((pm[a2] - pm[4 + b]) & 7):
                    mb |= 1 << pr
            ovb[b] = mb
            vB |= mb << (b * 6)
        sov = 0
        for pA in range(6):
            bb = 0
            for pB, (b1, b2) in enumerate(PAIRS4):
                if ((ovb[b1] >> pA) ^ (ovb[b2] >> pA)) & 1:
                    bb |= 1 << pB
            sov |= bb << (pA * 6)

        best_m = 99
        for sb_sig, oB24 in sB_list:
            lst = sigA_map.get(sb_sig ^ sov)
            if lst is None:
                continue
            cB = _popcount((~(oB24 ^ vB)) & mask24)
            if cB >= best_m:
                continue
            for oA24 in lst:
                tot = cB + _popcount((~(oA24 ^ vA)) & mask24)
                if tot < best_m:
                    best_m = tot
        out.append(best_m)
    return out


def _build_d8_dist_from_id():
    """Exact BFS cyclic-transposition distance from identity on all 5040 cyclic 8-orderings."""
    perms = [tuple([0] + list(p)) for p in itertools.permutations(range(1, 8))]
    p2i = {p: i for i, p in enumerate(perms)}
    dist_id = [-1] * len(perms)
    dist_id[0] = 0
    q = deque([0])
    while q:
        u = q.popleft()
        du = dist_id[u]
        pu = list(perms[u])
        for pos in range(8):
            nxt = list(pu)
            nxt_p = (pos + 1) & 7
            nxt[pos], nxt[nxt_p] = nxt[nxt_p], nxt[pos]
            if pos == 0 or pos == 7:
                z0 = nxt.index(0)
                nxt = nxt[z0:] + nxt[:z0]
            v = p2i[tuple(nxt)]
            if dist_id[v] == -1:
                dist_id[v] = du + 1
                q.append(v)
    if min(dist_id) < 0 or max(dist_id) != 12:
        _fail("unexpected Woodall D_8 diameter")
    return p2i, dist_id


def _woodall_d8(u, v, p2i, dist_id):
    """Exact Woodall cyclic-transposition distance D_8(u, v) = dist_id(u^{-1} o rev(v))."""
    pos_u = [0] * 8
    for idx, val in enumerate(u):
        pos_u[val] = idx
    rev_v = (v[0], v[7], v[6], v[5], v[4], v[3], v[2], v[1])
    mp = [pos_u[x] for x in rev_v]
    z0 = mp.index(0)
    canon = tuple(mp[z0:] + mp[:z0])
    return dist_id[p2i[canon]]


def verify_section1():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 1: ODD K_{4,4,2r+1} EXACT RANK-1 CONTINUOUS BARRIER ON RAW (D_{8,peel}, a_O)")
    print("=" * 88)

    # Canonical K_{4,4} core X_0 = 5, orb 0:
    rA = (0, 0, 1, 5)
    rB = (0, 0, 5, 5)
    x_mask = 0x800040061
    X0 = _popcount(x_mask)
    if X0 != 5:
        _fail("K_{4,4} core weight mismatch")

    # Verify (rA, rB, x_mask) satisfies ALL 64 K_{4,4} F_2-parity equations:
    # 48 K_{2,3}/K_{3,2} rotation-crossing compatibility equations + 16 K_{3,3} odd-crossing equations!
    k22_list = [
        (a1, a2, b1, b2)
        for a1 in range(4)
        for a2 in range(a1 + 1, 4)
        for b1 in range(4)
        for b2 in range(b1 + 1, 4)
    ]
    k22_idx = {k: i for i, k in enumerate(k22_list)}

    def triple_ori_1(ci, x, y, z):
        c = CYC4[ci]
        pos = {v: i for i, v in enumerate(c)}
        return 1 if ((pos[y] - pos[x]) & 3) < ((pos[z] - pos[x]) & 3) else 0

    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for b1, b2, b3 in itertools.combinations(range(4), 3):
                m_eq = (
                    (1 << k22_idx[(a1, a2, b1, b2)])
                    | (1 << k22_idx[(a1, a2, b1, b3)])
                    | (1 << k22_idx[(a1, a2, b2, b3)])
                )
                rhs_bit = 1 ^ (triple_ori_1(rA[a1], b1, b2, b3) ^ triple_ori_1(rA[a2], b1, b2, b3))
                if (_popcount(x_mask & m_eq) & 1) != rhs_bit:
                    _fail("K_{4,4} core failed K_{2,3} parity equation")
    for b1 in range(4):
        for b2 in range(b1 + 1, 4):
            for a1, a2, a3 in itertools.combinations(range(4), 3):
                m_eq = (
                    (1 << k22_idx[(a1, a2, b1, b2)])
                    | (1 << k22_idx[(a1, a3, b1, b2)])
                    | (1 << k22_idx[(a2, a3, b1, b2)])
                )
                rhs_bit = 1 ^ (triple_ori_1(rB[b1], a1, a2, a3) ^ triple_ori_1(rB[b2], a1, a2, a3))
                if (_popcount(x_mask & m_eq) & 1) != rhs_bit:
                    _fail("K_{4,4} core failed K_{3,2} parity equation")
    for A3 in itertools.combinations(range(4), 3):
        for B3 in itertools.combinations(range(4), 3):
            m_k33 = 0
            for a1, a2 in itertools.combinations(A3, 2):
                for b1, b2 in itertools.combinations(B3, 2):
                    m_k33 |= 1 << k22_idx[(a1, a2, b1, b2)]
            if (_popcount(x_mask & m_k33) & 1) != 1:
                _fail("K_{4,4} core failed K_{3,3} odd-crossing parity equation")

    # Compute exact a_O on the 4-rotation witness (strictly sharpening the 16-rotation FW support).
    wit_perms = (
        (0, 1, 5, 4, 2, 3, 6, 7),
        (0, 7, 6, 3, 2, 5, 4, 1),
        (0, 1, 4, 5, 2, 3, 7, 6),
        (0, 6, 7, 3, 2, 4, 5, 1),
    )
    a_vals = _compute_a_core_on_perms(rA, rB, x_mask, wit_perms)
    if a_vals != [7, 7, 9, 9]:
        _fail("unexpected a_O values on Section 1 witness: %s" % (a_vals,))

    p2i, dist_id = _build_d8_dist_from_id()
    D_sub = [[_woodall_d8(u, v, p2i, dist_id) for v in wit_perms] for u in wit_perms]
    D_peel_sub = [[max(1, val) for val in row] for row in D_sub]
    expected_D = [
        [12, 1, 10, 1],
        [1, 12, 1, 10],
        [10, 1, 12, 1],
        [1, 10, 1, 12],
    ]
    if D_sub != expected_D:
        _fail("D_8 submatrix mismatch: %s" % (D_sub,))
    if D_peel_sub != D_sub:
        _fail("antipode pair present in witness support")

    # Verify ZERO antipode pairs explicitly
    for i in range(4):
        for j in range(4):
            if D_sub[i][j] == 0:
                _fail("zero entry (antipode pair) found in D_sub")

    # Symbolic verification of y(delta) = ((1+d)/4, (1+d)/4, (1-d)/4, (1-d)/4) for ALL delta in [0, 1]:
    #   y(delta) = u0 + delta * u1 where u0 = (1/4, 1/4, 1/4, 1/4), u1 = (1/4, 1/4, -1/4, -1/4)
    u0 = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)]
    u1 = [Fraction(1, 4), Fraction(1, 4), Fraction(-1, 4), Fraction(-1, 4)]

    # Linear form a_O^T y(delta) = (a_O^T u0) + delta * (a_O^T u1)
    a0 = sum(Fraction(a_vals[i], 1) * u0[i] for i in range(4))
    a1 = sum(Fraction(a_vals[i], 1) * u1[i] for i in range(4))
    if a0 != Fraction(8, 1) or a1 != Fraction(-1, 1):
        _fail("symbolic a_O^T y(delta) mismatch")

    # Quadratic form y(delta)^T D_8 y(delta) = c0 + c1 * delta + c2 * delta^2
    c0 = sum(u0[i] * D_peel_sub[i][j] * u0[j] for i in range(4) for j in range(4))
    c1 = sum((u0[i] * D_peel_sub[i][j] * u1[j] + u1[i] * D_peel_sub[i][j] * u0[j]) for i in range(4) for j in range(4))
    c2 = sum(u1[i] * D_peel_sub[i][j] * u1[j] for i in range(4) for j in range(4))
    if c0 != Fraction(6, 1) or c1 != Fraction(0, 1) or c2 != Fraction(1, 2):
        _fail("symbolic quadratic mismatch: c0=%s c1=%s c2=%s" % (c0, c1, c2))

    # Explicit point verification on delta in {1/20, 1/10, 1/5, 2/5, 4/5}
    deltas = (
        Fraction(1, 20),
        Fraction(1, 10),
        Fraction(1, 5),
        Fraction(2, 5),
        Fraction(4, 5),
    )
    for delta in deltas:
        y = [u0[i] + delta * u1[i] for i in range(4)]
        if sum(y) != Fraction(1, 1) or any(val < 0 for val in y):
            _fail("y(delta) not in probability simplex")
        ay = sum(Fraction(a_vals[i], 1) * y[i] for i in range(4))
        qval = sum(y[i] * D_peel_sub[i][j] * y[j] for i in range(4) for j in range(4))
        expected_q = Fraction(6, 1) + Fraction(1, 2) * delta * delta
        if ay != Fraction(8, 1) - delta or qval != expected_q:
            _fail("grid evaluation mismatch at delta=%s" % (delta,))

    # Exact continuous gap for EVERY odd n = 2r + 1 >= 5 (verified symbolically & across r = 2..10):
    # H(4, 4, 2r+1) = 3*n^2 + 2*n + 7; continuous rank-1 value at delta = k/n:
    # X_0 + (8n - k) + (1/2) * (n^2 * (6 + (1/2)*(k/n)^2) - 12n) = 3*n^2 + 2*n + 5 + k^2/4 - k
    # => cont_gap(k) = k^2/4 - k - 2 (independent of odd n!)
    for r in range(2, 11):
        n = 2 * r + 1
        H_val = H_fn(4, 4, n)
        if H_val != 3 * n * n + 2 * n + 7:
            _fail("H(4,4,%d) formula mismatch" % n)
        for k in (2, 3, 4, 5):
            delta = Fraction(k, n)
            y = [u0[i] + delta * u1[i] for i in range(4)]
            qval = sum(y[i] * D_peel_sub[i][j] * y[j] for i in range(4) for j in range(4))
            cont_model = (
                Fraction(X0, 1)
                + Fraction(8 * n - k, 1)
                + Fraction(1, 2) * (Fraction(n * n, 1) * qval - Fraction(12 * n, 1))
            )
            gap = cont_model - Fraction(H_val, 1)
            expected_gap = Fraction(k * k, 4) - Fraction(k, 1) - Fraction(2, 1)
            if gap != expected_gap or gap >= 0:
                _fail("cont_gap mismatch at n=%d k=%d: %s" % (n, k, gap))

    gaps_k = [Fraction(k * k, 4) - Fraction(k, 1) - Fraction(2, 1) for k in (2, 3, 4, 5)]
    print("  Core: K_{4,4} X_0 = 5 orb 0 (rA=%s, rB=%s, x_mask=%s)" % (rA, rB, hex(x_mask)))
    print("  4-rotation support (sharpens 16-rot FW support): a_O = %s, antipode pairs = 0 (D_{8,peel} == D_8)" % (a_vals,))
    print("  Symbolic exact identity (ALL delta in [0, 1]): a_O^T y(delta) = 8 - delta, y^T D_8 y = 6 + (1/2) delta^2")
    print("  Explicitly verified at delta in {1/20, 1/10, 1/5, 2/5, 4/5}: 5/5 PASS")
    print("  Exact odd-n cont_gap(k) = (1/4) k^2 - k - 2 for k in {2,3,4,5}: %s (ALL < 0 for all odd n >= 5!)" % ([str(g) for g in gaps_k],))
    print("  [PASS] Section 1 verified in %s\n" % fmt_ms(t0))


# ============================================================================
# SECTION 2: PATH A (l = 3 POLYNOMIAL LADDER) EXACT WITT-THEOREM OBSTRUCTION
# ============================================================================
def _dim_S_formula(l, m, N):
    M = m + l
    Np = N + l
    l1 = _floor_div(l, 2)
    l2 = _ceil_div(l, 2)
    dx = _floor_div(M - 2, 2)
    dy = _floor_div(M - 3, 2)
    du = _floor_div(Np - 2, 2)
    dv = _floor_div(Np - 3, 2)
    W0 = max(0, du + 1) * max(0, dv + 1)
    d1 = max(0, du) * max(0, dv - l + 2)
    d2 = max(0, du - l + 2) * max(0, dv)
    dcap = max(0, du - l + 2) * max(0, dv - l + 2)
    c1 = W0 - d1
    c2 = W0 - d2
    over = W0 - (d1 + d2 - dcap)
    return Z_fn(M, Np) - l1 * (dx + 1) * c1 - l2 * (dy + 1) * c2 + l1 * l2 * over


def _cross3(u, v):
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _arcs_cross_S2(a, b, c, d):
    n1 = _cross3(a, b)
    n2 = _cross3(c, d)
    if n1 == (0, 0, 0) or n2 == (0, 0, 0):
        _fail("degenerate antipodal arc on S^2")
    w = _cross3(n1, n2)
    if w == (0, 0, 0):
        _fail("coplanar arcs on S^2")
    sa = _dot3(_cross3(w, b), n1)
    sb = _dot3(_cross3(a, w), n1)
    sc = _dot3(_cross3(w, d), n2)
    sd = _dot3(_cross3(c, w), n2)
    if sa == 0 or sb == 0 or sc == 0 or sd == 0:
        _fail("vertex lies on non-incident arc on S^2")
    return (sa > 0 and sb > 0 and sc > 0 and sd > 0) or (sa < 0 and sb < 0 and sc < 0 and sd < 0)


def _make_oct6_S2_harborth(l, m, N):
    S = 1000000000
    S_CL = 100000
    a_pos, a_neg = _floor_div(l, 2), l - _floor_div(l, 2)
    b_pos, b_neg = _ceil_div(m, 2), _floor_div(m, 2)
    c_pos, c_neg = _floor_div(N, 2), _ceil_div(N, 2)

    def build_pair(base_pos, base_neg, n_pos, n_neg, tang, seed):
        pts = []
        m_pos = (seed * 13 + 7, seed * 17 + 11, seed * 19 + 23)
        m_neg = (-seed * 29 - 5, -seed * 31 - 13, -seed * 37 - 17)
        for k in range(n_pos):
            d = k + 1
            bend = (d * d * 3 + seed, d * d * 5 + 2, d * d * 7 + 3)
            pts.append((
                S * base_pos[0] + 1000 * m_pos[0] + S_CL * d * tang[0] + bend[0],
                S * base_pos[1] + 1000 * m_pos[1] + S_CL * d * tang[1] + bend[1],
                S * base_pos[2] + 1000 * m_pos[2] + S_CL * d * tang[2] + bend[2],
            ))
        for k in range(n_neg):
            d = k + 1
            bend = (d * d * 11 + seed + 1, d * d * 13 + 5, d * d * 17 + 7)
            pts.append((
                S * base_neg[0] + 1000 * m_neg[0] - S_CL * d * tang[0] + bend[0],
                S * base_neg[1] + 1000 * m_neg[1] - S_CL * d * tang[1] + bend[1],
                S * base_neg[2] + 1000 * m_neg[2] - S_CL * d * tang[2] + bend[2],
            ))
        return pts

    A_pts = build_pair((1, 0, 0), (-1, 0, 0), a_pos, a_neg, (0, -7, 11), 1)
    B_pts = build_pair((0, 1, 0), (0, -1, 0), b_pos, b_neg, (7, 0, 11), 2)
    C_pts = build_pair((0, 0, 1), (0, 0, -1), c_pos, c_neg, (-7, 11, 0), 3)
    return A_pts, B_pts, C_pts


def _build_S_basis(l, m, N, s_nodes, t_nodes):
    M = m + l
    Np = N + l
    l1 = _floor_div(l, 2)
    dx = _floor_div(M - 2, 2)
    dy = _floor_div(M - 3, 2)
    du = _floor_div(Np - 2, 2)
    dv = _floor_div(Np - 3, 2)
    A1 = list(range(l1))
    A2 = list(range(l1, l))

    monomials = [
        (i, j, ip, jp)
        for i in range(dx + 1)
        for j in range(du + 1)
        for ip in range(dy + 1)
        for jp in range(dv + 1)
    ]
    nmon = len(monomials)
    mon_idx = {mon: idx for idx, mon in enumerate(monomials)}

    constraints = []
    for a in A1:
        sa_pows = [gf16_pow(s_nodes[a], ip) for ip in range(dy + 1)]
        ta_pows = [gf16_pow(t_nodes[a], j) for j in range(du + 1)]
        for i in range(dx + 1):
            for jp in range(dv + 1):
                row = [0] * nmon
                for j in range(du + 1):
                    for ip in range(dy + 1):
                        row[mon_idx[(i, j, ip, jp)]] = gf16_mul(ta_pows[j], sa_pows[ip])
                constraints.append(row)
        for b in range(l):
            if b == a:
                continue
            tb_pows = [gf16_pow(t_nodes[b], jp) for jp in range(dv + 1)]
            for i in range(dx + 1):
                for j in range(du + 1):
                    row = [0] * nmon
                    for ip in range(dy + 1):
                        for jp in range(dv + 1):
                            row[mon_idx[(i, j, ip, jp)]] = gf16_mul(sa_pows[ip], tb_pows[jp])
                    constraints.append(row)

    for a in A2:
        sa_pows = [gf16_pow(s_nodes[a], i) for i in range(dx + 1)]
        ta_pows = [gf16_pow(t_nodes[a], jp) for jp in range(dv + 1)]
        for j in range(du + 1):
            for ip in range(dy + 1):
                row = [0] * nmon
                for i in range(dx + 1):
                    for jp in range(dv + 1):
                        row[mon_idx[(i, j, ip, jp)]] = gf16_mul(sa_pows[i], ta_pows[jp])
                constraints.append(row)
        for b in range(l):
            if b == a:
                continue
            tb_pows = [gf16_pow(t_nodes[b], j) for j in range(du + 1)]
            for ip in range(dy + 1):
                for jp in range(dv + 1):
                    row = [0] * nmon
                    for i in range(dx + 1):
                        for j in range(du + 1):
                            row[mon_idx[(i, j, ip, jp)]] = gf16_mul(sa_pows[i], tb_pows[j])
                    constraints.append(row)

    basis = gf16_nullspace_basis(constraints, nmon)
    return monomials, basis


def _eval_poly_vec(basis_vecs, monomials, coords_list):
    npts = len(coords_list)
    nmon = len(monomials)
    max_i = max(mon[0] for mon in monomials)
    max_j = max(mon[1] for mon in monomials)
    max_ip = max(mon[2] for mon in monomials)
    max_jp = max(mon[3] for mon in monomials)

    out = [[0] * npts for _ in range(len(basis_vecs))]
    for pidx, (x, u, y, v) in enumerate(coords_list):
        xp = [1] * (max_i + 1)
        for k in range(1, max_i + 1):
            xp[k] = gf16_mul(xp[k - 1], x)
        up = [1] * (max_j + 1)
        for k in range(1, max_j + 1):
            up[k] = gf16_mul(up[k - 1], u)
        yp = [1] * (max_ip + 1)
        for k in range(1, max_ip + 1):
            yp[k] = gf16_mul(yp[k - 1], y)
        vp = [1] * (max_jp + 1)
        for k in range(1, max_jp + 1):
            vp[k] = gf16_mul(vp[k - 1], v)

        mvals = [gf16_mul(gf16_mul(xp[i], up[j]), gf16_mul(yp[ip], vp[jp])) for (i, j, ip, jp) in monomials]
        for bidx, bv in enumerate(basis_vecs):
            acc = 0
            for midx, c in enumerate(bv):
                if c:
                    mv = mvals[midx]
                    if mv:
                        acc ^= GF16_EXP[GF16_LOG[c] + GF16_LOG[mv]]
            out[bidx][pidx] = acc
    return out


def verify_section2():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 2: PATH A (l = 3 POLYNOMIAL LADDER) EXACT WITT-THEOREM OBSTRUCTION")
    print("=" * 88)

    cases = (
        (3, 3, 15, 8, 4, 4),
        (3, 4, 25, 17, 4, 6),
        (4, 4, 40, 30, 8, 8),
    )
    l = 3
    for m, N, exp_H, exp_dimS, exp_g_rest, exp_dimV in cases:
        H_val = H_fn(l, m, N)
        dimS_exp = _dim_S_formula(l, m, N)
        if H_val != exp_H or dimS_exp != exp_dimS:
            _fail("Path A formula mismatch on K_{3,%d,%d}" % (m, N))

        M = m + l
        Np = N + l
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

        lam_Bplus = lagrange_gf16(U_nodes + s_nodes)
        lam_Cplus = lagrange_gf16(W_nodes + t_nodes)

        def edge_grid(e):
            et, u, v = e
            if et == "BC":
                return (U_nodes[u], W_nodes[v], gf16_mul(lam_Bplus[u], lam_Cplus[v]))
            if et == "AC":
                return (s_nodes[u], W_nodes[v], gf16_mul(lam_Bplus[m + u], lam_Cplus[v]))
            return (U_nodes[v], t_nodes[u], gf16_mul(lam_Bplus[v], lam_Cplus[N + u]))

        monomials, S_basis = _build_S_basis(l, m, N, s_nodes, t_nodes)
        dimS = len(S_basis)
        if dimS != exp_dimS:
            _fail("dim S(3,%d,%d) mismatch: %d != %d" % (m, N, dimS, exp_dimS))

        cA, cB, cC = _make_oct6_S2_harborth(l, m, N)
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
        ne = len(edges)
        for i1 in range(ne):
            e1 = edges[i1]
            u1, v1 = endpoints(e1)
            p1, p2 = pts[u1], pts[v1]
            for i2 in range(i1 + 1, ne):
                e2 = edges[i2]
                u2, v2 = endpoints(e2)
                if u1 == u2 or u1 == v2 or v1 == u2 or v1 == v2:
                    continue
                if _arcs_cross_S2(p1, p2, pts[u2], pts[v2]):
                    T_D.append((e1, e2))
                    T_D.append((e2, e1))

        cr = _div_exact(len(T_D), 2)
        if cr != H_val:
            _fail("Oct(6) S^2 drawing of K_{3,%d,%d} did not attain H=%d (got %d)" % (m, N, H_val, cr))

        n_T = len(T_D)
        pair_to_idx = {pair: idx for idx, pair in enumerate(T_D)}
        swap_idx = [pair_to_idx[(f, e)] for (e, f) in T_D]
        weights_T = []
        coords_T = []
        mixA_indices = []
        rest_indices = []
        for idx, (e, f) in enumerate(T_D):
            xe, we, le = edge_grid(e)
            xf, wf, lf = edge_grid(f)
            coords_T.append((xe, we, xf, wf))
            weights_T.append(gf16_mul(gf16_mul(le, lf), gf16_mul(xe ^ xf, we ^ wf)))
            if (e[0] == "AB" and f[0] == "AC") or (e[0] == "AC" and f[0] == "AB"):
                mixA_indices.append(idx)
            else:
                rest_indices.append(idx)

        ev_full = _eval_poly_vec(S_basis, monomials, coords_T)
        rk_full = gf16_rank(ev_full, n_T)

        def gram_rank(mat, idx_subset):
            R = len(mat)
            G = [[0] * R for _ in range(R)]
            for r1 in range(R):
                v1 = mat[r1]
                for r2 in range(r1, R):
                    v2 = mat[r2]
                    acc = 0
                    for idx in idx_subset:
                        a = v1[idx]
                        if a == 0:
                            continue
                        b = v2[swap_idx[idx]]
                        if b == 0:
                            continue
                        acc ^= gf16_mul(weights_T[idx], gf16_mul(a, b))
                    G[r1][r2] = acc
                    G[r2][r1] = acc
            return gf16_rank(G, R)

        gr_full = gram_rank(ev_full, range(n_T))
        gr_rest = gram_rank(ev_full, rest_indices)

        # Build local Hankel space V_Hankel = V1 + V2 on T_D^{mix(A)}
        alpha_A = lagrange_gf16(t_nodes)
        beta_B = lagrange_gf16(U_nodes)
        gamma_C = lagrange_gf16(W_nodes)
        dB = _floor_div(m, 2) - 1
        dC = _ceil_div(N, 2) - 1
        dBp = _ceil_div(m, 2) - 1
        dCp = _floor_div(N, 2) - 1

        V1_rows = []
        for i in range(dB + 1):
            for j in range(dC + 1):
                row = [0] * n_T
                for idx in mixA_indices:
                    e, f = T_D[idx]
                    if e[0] == "AB" and f[0] == "AC":
                        a1, b = e[1], e[2]
                        a2, c = f[1], f[2]
                        g3 = gf16_mul(
                            gf16_mul(alpha_A[a1], beta_B[b]),
                            gf16_mul(gf16_mul(alpha_A[a2], gamma_C[c]), t_nodes[a1] ^ t_nodes[a2]),
                        )
                        scale = gf16_mul(g3, gf16_inv(weights_T[idx]))
                        row[idx] = gf16_mul(scale, gf16_mul(gf16_pow(U_nodes[b], i), gf16_pow(W_nodes[c], j)))
                V1_rows.append(row)

        V2_rows = []
        for k in range(dBp + 1):
            for ll in range(dCp + 1):
                row = [0] * n_T
                for idx in mixA_indices:
                    e, f = T_D[idx]
                    if e[0] == "AC" and f[0] == "AB":
                        b = f[2]
                        c = e[2]
                        row[idx] = gf16_mul(gf16_pow(U_nodes[b], k), gf16_pow(W_nodes[c], ll))
                V2_rows.append(row)

        V_all = V1_rows + V2_rows
        rk_V = gf16_rank(V_all, n_T)
        gr_V = gram_rank(V_all, range(n_T))

        # Exact cross-pairing Omega_D(S, V_Hankel)
        cross_rows = []
        for r1 in range(dimS):
            v1 = ev_full[r1]
            crow = []
            for r2 in range(len(V_all)):
                v2 = V_all[r2]
                acc = 0
                for idx in mixA_indices:
                    a = v1[idx]
                    if a == 0:
                        continue
                    b = v2[swap_idx[idx]]
                    if b == 0:
                        continue
                    acc ^= gf16_mul(weights_T[idx], gf16_mul(a, b))
                crow.append(acc)
            cross_rows.append(crow)
        rk_cross = gf16_rank(cross_rows, len(V_all))
        V_perp = gf16_nullspace_basis(cross_rows, len(V_all))

        if rk_full != dimS or gr_full != 0:
            _fail("S(3,%d,%d) failed full-rank isotropy on full T_D" % (m, N))
        if gr_rest != exp_g_rest:
            _fail("G_rest mismatch on K_{3,%d,%d}: got %d expected %d" % (m, N, gr_rest, exp_g_rest))
        if rk_V != exp_dimV or gr_V != 0:
            _fail("V_Hankel failed full-rank isotropy on K_{3,%d,%d}" % (m, N))
        if rk_cross != exp_dimV or len(V_perp) != 0:
            _fail("Witt obstruction failed on K_{3,%d,%d}: rk_cross=%d, dim V_perp=%d" % (m, N, rk_cross, len(V_perp)))

        print(
            "  K_{3,%d,%d} (cr=%d==H): rk(S)=%d/%d (G_full=0) | G_rest=%d > 0 | "
            "dim(V_H)=%d (G_V=0) | rk(Omega(S,V_H))=%d/%d => max_iso(S+V_H)=%d (+0 gain!)"
            % (m, N, cr, rk_full, dimS, gr_rest, rk_V, rk_cross, exp_dimV, dimS)
        )

    print("  [PASS] Section 2 verified in %s\n" % fmt_ms(t0))


# ============================================================================
# SECTION 3: PATH C (ALL-ODD 9-BLOCK DECOUPLING & SECTOR-LOCAL HANKEL CHARGING)
# ============================================================================
BLOCK_OF_TYPES = {
    ((0, 1), (0, 1)): 0,
    ((0, 2), (0, 2)): 1,
    ((1, 2), (1, 2)): 2,
    ((0, 1), (0, 2)): 3,
    ((0, 2), (0, 1)): 4,
    ((0, 1), (1, 2)): 5,
    ((1, 2), (0, 1)): 6,
    ((0, 2), (1, 2)): 7,
    ((1, 2), (0, 2)): 8,
}
SWAP_BID = {0: 0, 1: 1, 2: 2, 3: 4, 4: 3, 5: 6, 6: 5, 7: 8, 8: 7}


def _orient2(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def _seg_cross_2d(p1, p2, q1, q2):
    o1 = _orient2(p1, p2, q1)
    o2 = _orient2(p1, p2, q2)
    o3 = _orient2(q1, q2, p1)
    o4 = _orient2(q1, q2, p2)
    if o1 == 0 or o2 == 0 or o3 == 0 or o4 == 0:
        _fail("collinear triple in 2D drawing")
    return ((o1 > 0) != (o2 > 0)) and ((o3 > 0) != (o4 > 0))


def _cyclic_order_2d(v_pt, nbr_pts):
    vx, vy = v_pt
    upper = []
    lower = []
    for key, (px, py) in nbr_pts:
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
                    _fail("collinear rays in 2D cyclic order")
                if cr < 0:
                    pos = idx
                    break
            res.insert(pos, item)
        return [x[0] for x in res]

    return sort_half(upper) + sort_half(lower)


def _make_int_harborth_rect(l, m, n):
    dirs = ((1000, 0), (-500, 866), (-500, -866))
    sizes = (l, m, n)
    pts = []
    for p in range(3):
        dx, dy = dirs[p]
        nx, ny = -dy, dx
        sz = sizes[p]
        h1 = _ceil_div(sz, 2)
        h2 = sz - h1
        for i in range(h1):
            rad = 1000 + 200 * i
            eps = 3 * (i + 1) * (i + 1) + (p + 1)
            pts.append((rad * dx + eps * nx, rad * dy + eps * ny))
        for i in range(h2):
            rad = 100000 + 20000 * i
            eps = 3 * (i + 1) * (i + 1) + (p + 2)
            pts.append((-rad * dx + eps * nx, -rad * dy + eps * ny))
    return pts


def _make_int_M0_rect(l, m, n):
    dirs = ((1000, 0), (-500, 866), (-500, -866))
    pts = []
    for p, sz in enumerate((l, m, n)):
        dx, dy = dirs[p]
        nx, ny = -dy, dx
        for j in range(sz):
            rad = 100000 + 10000 * j
            eps = 3 * (j + 1) * (j + 1) + (p + 1)
            pts.append((rad * dx + eps * nx, rad * dy + eps * ny))
    return pts


def _make_int_nested_6ray(n):
    h1 = _floor_div(n, 2)
    h2 = n - h1
    pts = []
    for i in range(h1):
        pts.append((13 * (i + 1) + 5, 1000000 + 100000 * i))
    for i in range(h2):
        pts.append((-17 * (i + 1) - 7, -1000000 - 100000 * i))
    for i in range(h1):
        pts.append((1000000 + 100000 * i, 19 * (i + 1) + 11))
    for i in range(h2):
        pts.append((-1000000 - 100000 * i, -23 * (i + 1) - 13))
    for i in range(h1):
        rad = 100 + 10 * i
        pts.append((100 * rad - 3 * i - 1, 17 * rad + 5 * i + 2))
    for i in range(h2):
        rad = 100 + 10 * i
        pts.append((-100 * rad + 3 * i + 2, -17 * rad - 5 * i - 1))
    return pts


def _build_tripartite_graph(l, m, n):
    V = l + m + n
    parts = [0] * l + [1] * m + [2] * n
    offsets = (0, l, l + m)
    sizes = (l, m, n)
    edges = [(u, v) for u in range(V) for v in range(u + 1, V) if parts[u] != parts[v]]
    ind_pairs = [
        (i, j)
        for i in range(len(edges))
        for j in range(i + 1, len(edges))
        if edges[i][0] not in edges[j] and edges[i][1] not in edges[j]
    ]
    return V, parts, offsets, sizes, edges, ind_pairs


def _make_odd_9block_basis(a, b, c):
    boxes = (
        (a - 1, b - 1, a - 1, b - 1),
        (a - 1, c - 1, a - 1, c - 1),
        (b - 1, c - 1, b - 1, c - 1),
        (a - 1, b - 1, a - 1, c),
        (a - 1, c - 1, a - 1, b),
        (a - 1, b - 1, b - 1, c),
        (b - 1, c - 1, a, b - 1),
        (a - 1, c - 1, b, c - 1),
        (b - 1, c - 1, a, c - 1),
    )
    basis = []
    block_dims = []
    for bid, (d0, d1, d2, d3) in enumerate(boxes):
        cnt = 0
        for e0 in range(d0 + 1):
            for e1 in range(d1 + 1):
                for e2 in range(d2 + 1):
                    for e3 in range(d3 + 1):
                        basis.append((bid, (e0, e1, e2, e3)))
                        cnt += 1
        block_dims.append(cnt)
    return basis, block_dims


def _diff_factor_9blk(bid, u1, v1, u2, v2, node_val):
    if bid in (0, 1, 2):
        return gf16_mul(node_val[u1] ^ node_val[u2], node_val[v1] ^ node_val[v2])
    if bid in (3, 4):
        return node_val[u1] ^ node_val[u2]
    if bid == 5:
        return node_val[v1] ^ node_val[u2]
    if bid == 6:
        return node_val[u1] ^ node_val[v2]
    return node_val[v1] ^ node_val[v2]


def _eval_mono_9blk(exps, u1, v1, u2, v2, node_val):
    p0 = gf16_pow(node_val[u1], exps[0])
    p1 = gf16_pow(node_val[v1], exps[1])
    p2 = gf16_pow(node_val[u2], exps[2])
    p3 = gf16_pow(node_val[v2], exps[3])
    return gf16_mul(gf16_mul(p0, p1), gf16_mul(p2, p3))


def _check_9block_case(a, b, c, exp_m0_rank, check_cycle_exhaustive=True):
    l, m, n = 2 * a + 1, 2 * b + 1, 2 * c + 1
    H_val = H_fn(l, m, n)
    V, parts, _, _, edges, ind_pairs = _build_tripartite_graph(l, m, n)
    tA = [3 + 11 * i for i in range(l)]
    xB = [509 + 17 * j for j in range(m)]
    uC = [2017 + 29 * k for k in range(n)]
    node_val = tA + xB + uC
    wt_val = lagrange_gf16(tA) + lagrange_gf16(xB) + lagrange_gf16(uC)
    basis, block_dims = _make_odd_9block_basis(a, b, c)
    nb = len(basis)
    if nb != H_val:
        _fail("9-block dim %d != H=%d" % (nb, H_val))

    # Count off-diagonal disjoint-support block pairs
    matching_pairs = 0
    disjoint_pairs = 0
    for b1 in range(9):
        for b2 in range(9):
            if SWAP_BID[b1] == b2:
                matching_pairs += 1
            else:
                disjoint_pairs += 1
    if matching_pairs != 9 or disjoint_pairs != 72:
        _fail("9-block pairing count mismatch")

    # Exhaustive cycle-space membership check d_2 H_{P,Q} == 0 at every vertex
    if check_cycle_exhaustive:
        inc = [[] for _ in range(V)]
        for e in edges:
            inc[e[0]].append(e)
            inc[e[1]].append(e)
        by_bid = {i: [] for i in range(9)}
        for item in basis:
            by_bid[item[0]].append(item)
        for b1 in range(9):
            b2 = SWAP_BID[b1]
            for _, exP in by_bid[b1]:
                for _, exQ in by_bid[b2]:
                    for e in edges:
                        u1, v1 = (e[0], e[1]) if parts[e[0]] < parts[e[1]] else (e[1], e[0])
                        et1 = (parts[u1], parts[v1])
                        lam_e = gf16_mul(wt_val[u1], wt_val[v1])
                        for w in range(V):
                            s = 0
                            for f in inc[w]:
                                u2, v2 = (f[0], f[1]) if parts[f[0]] < parts[f[1]] else (f[1], f[0])
                                et2 = (parts[u2], parts[v2])
                                if BLOCK_OF_TYPES[(et1, et2)] != b1:
                                    continue
                                df = _diff_factor_9blk(b1, u1, v1, u2, v2, node_val)
                                if e[0] in f or e[1] in f:
                                    if df != 0:
                                        _fail("nonzero diff_factor on adjacent edges")
                                    continue
                                lam_f = gf16_mul(wt_val[u2], wt_val[v2])
                                vp = _eval_mono_9blk(exP, u1, v1, u2, v2, node_val)
                                vq = _eval_mono_9blk(exQ, u2, v2, u1, v1, node_val)
                                s ^= gf16_mul(gf16_mul(lam_e, lam_f), gf16_mul(df, gf16_mul(vp, vq)))
                            if s != 0:
                                _fail("9-block cycle-space boundary failure")

    # Evaluate on both Harborth 6-ray (full rank) and M = 0 (collapsed rank)
    def eval_pts(pts):
        T_ord = []
        for ei, ej in ind_pairs:
            e1, e2 = edges[ei], edges[ej]
            if _seg_cross_2d(pts[e1[0]], pts[e1[1]], pts[e2[0]], pts[e2[1]]):
                t1 = (parts[e1[0]], parts[e1[1]]) if parts[e1[0]] < parts[e1[1]] else (parts[e1[1]], parts[e1[0]])
                t2 = (parts[e2[0]], parts[e2[1]]) if parts[e2[0]] < parts[e2[1]] else (parts[e2[1]], parts[e2[0]])
                T_ord.append((e1, e2, BLOCK_OF_TYPES[(t1, t2)]))
                T_ord.append((e2, e1, BLOCK_OF_TYPES[(t2, t1)]))

        cols_by_bid = {i: [] for i in range(9)}
        col_info = []
        for ci, (e1, e2, bid) in enumerate(T_ord):
            cols_by_bid[bid].append(ci)
            u1, v1 = (e1[0], e1[1]) if parts[e1[0]] < parts[e1[1]] else (e1[1], e1[0])
            u2, v2 = (e2[0], e2[1]) if parts[e2[0]] < parts[e2[1]] else (e2[1], e2[0])
            lam1 = gf16_mul(wt_val[u1], wt_val[v1])
            df = _diff_factor_9blk(bid, u1, v1, u2, v2, node_val)
            col_info.append((u1, v1, u2, v2, gf16_mul(lam1, gf16_sqrt(df))))

        blk_mats = {i: [] for i in range(9)}
        for bid, exps in basis:
            row = []
            for ci in cols_by_bid[bid]:
                u1, v1, u2, v2, sc = col_info[ci]
                row.append(gf16_mul(sc, _eval_mono_9blk(exps, u1, v1, u2, v2, node_val)))
            blk_mats[bid].append(row)

        col_pos = {}
        for bid in range(9):
            for p, ci in enumerate(cols_by_bid[bid]):
                col_pos[ci] = p

        for b1 in range(9):
            b2 = SWAP_BID[b1]
            if b1 > b2:
                continue
            M1, M2 = blk_mats[b1], blk_mats[b2]
            perm = [col_pos[ci ^ 1] for ci in cols_by_bid[b1]]
            for r1 in M1:
                for r2 in M2:
                    s = 0
                    for p, v1 in enumerate(r1):
                        if v1:
                            v2 = r2[perm[p]]
                            if v2:
                                s ^= gf16_mul(v1, v2)
                    if s != 0:
                        _fail("9-block isotropy violation")

        rk_tot = sum(gf16_rank(blk_mats[bid]) if blk_mats[bid] and blk_mats[bid][0] else 0 for bid in range(9))
        return _div_exact(len(T_ord), 2), rk_tot

    cr_h, rk_h = eval_pts(_make_int_harborth_rect(l, m, n))
    cr_m0, rk_m0 = eval_pts(_make_int_M0_rect(l, m, n))
    if cr_h != H_val or rk_h != nb:
        _fail("9-block Harborth check failed on K_{%d,%d,%d}: cr=%d rk=%d" % (l, m, n, cr_h, rk_h))
    if rk_m0 != exp_m0_rank:
        _fail("9-block M=0 rank mismatch on K_{%d,%d,%d}: got %d expected %d" % (l, m, n, rk_m0, exp_m0_rank))
    return nb, cr_h, rk_h, cr_m0, rk_m0


def _local_hankel_ranks_rect(l, m, n, pts):
    V, parts, offsets, sizes, edges, ind_pairs = _build_tripartite_graph(l, m, n)
    cb = [0, 0, 0]
    cm = [0, 0, 0]
    for ei, ej in ind_pairs:
        u1, v1 = edges[ei]
        u2, v2 = edges[ej]
        if _seg_cross_2d(pts[u1], pts[v1], pts[u2], pts[v2]):
            cnt = [0, 0, 0]
            for x in (u1, v1, u2, v2):
                cnt[parts[x]] += 1
            tp = tuple(cnt)
            if tp == (2, 2, 0):
                cb[0] += 1
            elif tp == (2, 0, 2):
                cb[1] += 1
            elif tp == (0, 2, 2):
                cb[2] += 1
            elif tp == (2, 1, 1):
                cm[0] += 1
            elif tp == (1, 2, 1):
                cm[1] += 1
            elif tp == (1, 1, 2):
                cm[2] += 1

    nodes = (
        [3 + 11 * i for i in range(l)],
        [509 + 17 * j for j in range(m)],
        [2017 + 29 * k for k in range(n)],
    )
    other_pairs = ((1, 2), (0, 2), (0, 1))
    max_rks = []
    for p0, p1 in other_pairs:
        s0, s1 = sizes[p0], sizes[p1]
        max_rks.append(min(_floor_div(s0, 2) * _ceil_div(s1, 2), _ceil_div(s0, 2) * _floor_div(s1, 2)))

    rhos_by_part = [[], [], []]
    for v in range(V):
        pv = parts[v]
        p0, p1 = other_pairs[pv]
        s0, s1 = sizes[p0], sizes[p1]
        nbr_pts = [(u, pts[u]) for u in range(V) if parts[u] != pv]
        rot_v = _cyclic_order_2d(pts[v], nbr_pts)
        pos0 = [0] * s0
        pos1 = [0] * s1
        for idx, u in enumerate(rot_v):
            pu = parts[u]
            if pu == p0:
                pos0[u - offsets[p0]] = idx
            else:
                pos1[u - offsets[p1]] = idx
        M = [[1 if pos0[i] < pos1[j] else 0 for j in range(s1)] for i in range(s0)]

        dB1 = _floor_div(s0, 2) - 1
        dC1 = _ceil_div(s1, 2) - 1
        dB2 = _ceil_div(s0, 2) - 1
        dC2 = _floor_div(s1, 2) - 1
        lB = lagrange_gf16(nodes[p0])
        lC = lagrange_gf16(nodes[p1])
        pB = [[gf16_pow(nodes[p0][b], k) for k in range(s0 - 1)] for b in range(s0)]
        pC = [[gf16_pow(nodes[p1][c], k) for k in range(s1 - 1)] for c in range(s1)]
        nr = (dB1 + 1) * (dC1 + 1)
        nc = (dB2 + 1) * (dC2 + 1)
        Hmat = [[0] * nc for _ in range(nr)]
        for i in range(dB1 + 1):
            for j in range(dC1 + 1):
                rid = i * (dC1 + 1) + j
                for k in range(dB2 + 1):
                    for ll in range(dC2 + 1):
                        cid = k * (dC2 + 1) + ll
                        s = 0
                        for b in range(s0):
                            lb = lB[b]
                            pb_ik = pB[b][i + k]
                            mb = M[b]
                            for c in range(s1):
                                if mb[c]:
                                    s ^= gf16_mul(gf16_mul(lb, lC[c]), gf16_mul(pb_ik, pC[c][j + ll]))
                        Hmat[rid][cid] = s
        rhos_by_part[pv].append(gf16_rank(Hmat, nc))

    return (cb[0], cb[1], cb[2], cm[0], cm[1], cm[2]), rhos_by_part, max_rks


def _thm1_order_bound(part_sz, rhos):
    if part_sz < 3:
        return Fraction(0, 1)
    if (part_sz & 1) == 1:
        s = _floor_div(part_sz - 1, 2)
        sr = sorted(rhos, reverse=True)
        tot = 0
        for j in range(1, 2 * s):
            w = _floor_div(2 * s - j + 1, 2)
            tot += w * sr[j - 1]
        return Fraction(2 * tot, 1)
    s = _floor_div(part_sz, 2)
    num = 0
    for skip in range(part_sz):
        sr = sorted([rhos[i] for i in range(part_sz) if i != skip], reverse=True)
        for j in range(1, 2 * s - 2):
            w = _floor_div(2 * s - 2 - j + 1, 2)
            num += w * sr[j - 1]
    return Fraction(num, s - 1)


def _rat_circle_pt(num, den):
    """Exact stereographic rational point ((den^2 - num^2)/(den^2 + num^2), 2*num*den/(den^2 + num^2)) with ZERO '/'."""
    n2 = num * num
    d2 = den * den
    denom = d2 + n2
    return (Fraction(d2 - n2, denom), Fraction(2 * num * den, denom))


def _verify_split_disk_k444_d1():
    """Exact rational-circle Split-Disk D_split(4; d=1) on K_{4,4,4} (n_in=3, n_out=1, r=2)."""
    r = 2
    n_in = 3
    n_out = 1
    N = 4 * r  # 8
    top_pts = [_rat_circle_pt(k + 1, r) for k in range(2 * r)]
    # t_bot = -1 / (t_top + 1/10000) = -10000*r / (10000*(k+1) + r)
    bot_pts = [_rat_circle_pt(-10000 * r, 10000 * (k + 1) + r) for k in range(2 * r)]
    V = top_pts + bot_pts
    eps = Fraction(1, 100000000)
    A_in = [((i - n_in) * eps, (1 + (i & 1)) * eps * eps) for i in range(n_in)]
    A_out = [((i - n_out) * eps, (1 + (i & 1)) * eps * eps) for i in range(n_out)]

    def count_star_pair(P):
        c_AB = c_CA = c_AB_AC = 0
        for i in range(len(P)):
            for i2 in range(i + 1, len(P)):
                for j1 in range(N):
                    for j2 in range(N):
                        if j1 == j2:
                            continue
                        if _seg_cross_2d(P[i], V[j1], P[i2], V[j2]):
                            b1 = (j1 & 1) == 0
                            b2 = (j2 & 1) == 0
                            if b1 and b2:
                                c_AB += 1
                            elif (not b1) and (not b2):
                                c_CA += 1
                            else:
                                c_AB_AC += 1
        return c_AB, c_CA, c_AB_AC

    ab1, ca1, mix1 = count_star_pair(A_in)
    ab2, ca2, mix2 = count_star_pair(A_out)
    X_AB = ab1 + ab2
    X_CA = ca1 + ca2
    c_A = mix1 + mix2

    B_idx = [2 * k for k in range(2 * r)]
    C_idx = [2 * k + 1 for k in range(2 * r)]
    eBC = [(bi, ci) for bi in B_idx for ci in C_idx]
    X_BC = 0
    for i in range(len(eBC)):
        u1, v1 = sorted(eBC[i])
        for j in range(i + 1, len(eBC)):
            u2, v2 = sorted(eBC[j])
            if (u1 < u2 < v1 < v2) or (u2 < u1 < v2 < v1):
                X_BC += 1

    c_B = c_C = 0
    for u in A_out:
        for kv in range(N):
            is_B = (kv & 1) == 0
            for bi, ci in eBC:
                if kv == bi or kv == ci:
                    continue
                if _seg_cross_2d(u, V[kv], V[bi], V[ci]):
                    if is_B:
                        c_B += 1
                    else:
                        c_C += 1

    sec_true = (X_AB, X_CA, X_BC, c_A, c_B, c_C)
    sec_H = sector_harborth(4, 4, 4)
    ex = tuple(sec_true[i] - sec_H[i] for i in range(6))
    return sec_true, sec_H, ex


def verify_section3():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 3: PATH C (ALL-ODD 9-BLOCK DECOUPLING & SECTOR-LOCAL HANKEL CHARGING)")
    print("=" * 88)

    # Part 3A: All-odd 9-block decoupling & M = 0 rank collapse on K_{3,3,3} and K_{3,3,5}
    nb333, crh333, rkh333, crm333, rkm333 = _check_9block_case(1, 1, 1, exp_m0_rank=3, check_cycle_exhaustive=True)
    nb335, crh335, rkh335, crm335, rkm335 = _check_9block_case(1, 1, 2, exp_m0_rank=9, check_cycle_exhaustive=True)
    print(
        "  [3A] All-odd 9-block space (72/81 support-forced zeros: 66 off-diagonal + 6 diagonal mixed-block zeros, exact cycle space):"
    )
    print(
        "       K_{3,3,3} (H=15): Harborth cr=%d rk=%d/%d | M=0 cr=%d rk=%d/%d (20%% collapse!)"
        % (crh333, rkh333, nb333, crm333, rkm333, nb333)
    )
    print(
        "       K_{3,3,5} (H=39): Harborth cr=%d rk=%d/%d | M=0 cr=%d rk=%d/%d (23%% collapse!)"
        % (crh335, rkh335, nb335, crm335, rkm335, nb335)
    )

    # Part 3B-1: Odd Harborth 6-ray K_{5,5,5} attaining H = 192 (zero excess, tot_lost = 30, sum_def = 48)
    sec_555, rhos_555, mr_555 = _local_hankel_ranks_rect(5, 5, 5, _make_int_harborth_rect(5, 5, 5))
    sec_H_555 = sector_harborth(5, 5, 5)
    ex_555 = tuple(sec_555[i] - sec_H_555[i] for i in range(6))
    lost_555 = sum(sum(mr_555[p] - r for r in rhos_555[p]) for p in range(3))
    hlbs_555 = [_thm1_order_bound(5, rhos_555[p]) for p in range(3)]
    sum_def_555 = sum(Fraction(sec_H_555[3 + p], 1) - hlbs_555[p] for p in range(3))
    if sum(sec_555) != 192 or ex_555 != (0, 0, 0, 0, 0, 0):
        _fail("K_{5,5,5} Harborth 6-ray did not achieve zero excess: %s" % (ex_555,))
    if mr_555 != [6, 6, 6] or any(r != 4 for part in rhos_555 for r in part):
        _fail("K_{5,5,5} local Hankel ranks not identically 4/6: %s" % (rhos_555,))
    if lost_555 != 30 or sum_def_555 != Fraction(48, 1):
        _fail("K_{5,5,5} lost_rank/deficit mismatch: lost=%d def=%s" % (lost_555, sum_def_555))
    print(
        "  [3B-1] Odd Harborth 6-ray K_{5,5,5} (attains H=192): cr=%d==H, sector excess=%s, "
        "all 15 vertices rho_v=4/6 => tot_lost=%d, order-stat Hankel sum_def=%s (excess/lost = 0/30 = 0!)"
        % (sum(sec_555), ex_555, lost_555, sum_def_555)
    )

    # Part 3B-2: Nested 6-Ray K_{4,4,4} (pure excess == (0,0,0), tot_lost == 32)
    sec_n4, rhos_n4, mr_n4 = _local_hankel_ranks_rect(4, 4, 4, _make_int_nested_6ray(4))
    sec_H_444 = sector_harborth(4, 4, 4)
    ex_n4 = tuple(sec_n4[i] - sec_H_444[i] for i in range(6))
    lost_n4 = sum(sum(mr_n4[p] - r for r in rhos_n4[p]) for p in range(3))
    if ex_n4[:3] != (0, 0, 0) or lost_n4 != 32:
        _fail("Nested 6-Ray K_{4,4,4} mismatch: ex=%s lost=%d" % (ex_n4, lost_n4))
    print(
        "  [3B-2] Nested 6-Ray K_{4,4,4}: pure excess=%s, mixed excess=%s, rho=(A:%s,B:%s,C:%s), tot_lost=%d"
        % (ex_n4[:3], ex_n4[3:], rhos_n4[0], rhos_n4[1], rhos_n4[2], lost_n4)
    )

    # Part 3B-3: Split-Disk d = 1 on K_{4,4,4} (total mixed excess == -8 < 0)
    sec_sd, sec_H_sd, ex_sd = _verify_split_disk_k444_d1()
    mix_ex_sd = sum(ex_sd[3:])
    if mix_ex_sd != -8 or mix_ex_sd >= 0:
        _fail("Split-Disk d=1 K_{4,4,4} mixed excess mismatch: %s (sum=%d)" % (ex_sd, mix_ex_sd))
    print(
        "  [3B-3] Split-Disk d=1 K_{4,4,4}: cr=%d vs H=%d | pure excess=%s, mixed excess=%s (total mixed excess = %d < 0!)"
        % (sum(sec_sd), sum(sec_H_sd), ex_sd[:3], ex_sd[3:], mix_ex_sd)
    )
    print("  [PASS] Section 3 verified in %s\n" % fmt_ms(t0))


# ============================================================================
# SECTION 4: UNIFIED ONE-HEAVY-ANTIPODAL-STAR Q_k BARRIER
#            (K_{4,5,5} Axis C on Q_{28}, K_{3,5,6} Axes C & B on Q_{21} & Q_{28})
# ============================================================================
def _f2_nullspace(rows, nbits):
    A = list(rows)
    pivs = []
    row = 0
    for col in range(nbits):
        bit = 1 << col
        piv = next((i for i in range(row, len(A)) if A[i] & bit), None)
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        ar = A[row]
        for i in range(len(A)):
            if i != row and (A[i] & bit):
                A[i] ^= ar
        pivs.append(col)
        row += 1
    ps = set(pivs)
    return [
        (1 << fc) | sum((((A[ri] >> fc) & 1) << pc) for ri, pc in enumerate(pivs))
        for fc in range(nbits)
        if fc not in ps
    ]


def _build_klm2_parity_system(l, m):
    """Build exact from-scratch K_{l, m, 2} X0-free parity system in canonical star-of-(M-1) basis."""
    M = l + m
    u_v, v_v = M, M + 1
    V = M + 2
    of = [0] * l + [1] * m + [2] * 2
    edges = [(i, j) for i in range(V) for j in range(i + 1, V) if of[i] != of[j]]
    pairs = [
        (a, b)
        for a in range(len(edges))
        for b in range(a + 1, len(edges))
        if edges[a][0] not in edges[b] and edges[a][1] not in edges[b]
    ]
    pidx = {p: i for i, p in enumerate(pairs)}
    at = {v: [i for i, e in enumerate(edges) if v in e] for v in range(V)}

    # Exact rectilinear reference drawing on moment curve (i+1, (i+1)^2)
    pts = [(i + 1, (i + 1) * (i + 1)) for i in range(V)]
    r0 = 0
    for idx, (a, b) in enumerate(pairs):
        e1, e2 = edges[a], edges[b]
        if _seg_cross_2d(pts[e1[0]], pts[e1[1]], pts[e2[0]], pts[e2[1]]):
            r0 |= 1 << idx

    cols = []
    for a, e in enumerate(edges):
        for v in range(V):
            if v in e:
                continue
            msk = 0
            for b in at[v]:
                f = edges[b]
                if e[0] in f or e[1] in f:
                    continue
                msk |= 1 << pidx[(a, b) if a < b else (b, a)]
            if msk:
                cols.append(msk)

    H2 = _f2_nullspace(cols, len(pairs))
    X0 = [
        i
        for i, (a, b) in enumerate(pairs)
        if u_v not in edges[a] and u_v not in edges[b] and v_v not in edges[a] and v_v not in edges[b]
    ]
    X1u = [
        i
        for i, (a, b) in enumerate(pairs)
        if (u_v in edges[a] or u_v in edges[b]) and v_v not in edges[a] and v_v not in edges[b]
    ]
    X2 = [
        i
        for i, (a, b) in enumerate(pairs)
        if (u_v in edges[a] and v_v in edges[b]) or (v_v in edges[a] and u_v in edges[b])
    ]

    # Eliminate X0
    B = list(H2)
    r = 0
    for col in X0:
        bit = 1 << col
        p = next((i for i in range(r, len(B)) if B[i] & bit), None)
        if p is None:
            continue
        B[r], B[p] = B[p], B[r]
        br = B[r]
        for i in range(len(B)):
            if i != r and (B[i] & bit):
                B[i] ^= br
        r += 1
    no_x0 = B[r:]

    km1_edges = [(i, j) for i in range(M - 1) for j in range(i + 1, M - 1)]
    star_edges = [(i, M - 1) for i in range(M - 1)]
    km_edges = km1_edges + star_edges
    km_eidx = {e: i for i, e in enumerate(km_edges)}
    qdim = len(km1_edges)

    x2_by_e = [[] for _ in range(len(km_edges))]
    for c in X2:
        e1, e2 = edges[pairs[c][0]], edges[pairs[c][1]]
        v1 = e1[0] if e1[1] in (u_v, v_v) else e1[1]
        v2 = e2[0] if e2[1] in (u_v, v_v) else e2[1]
        x2_by_e[km_eidx[(min(v1, v2), max(v1, v2))]].append(c)

    C = list(no_x0)
    r2 = 0
    for ei in range(qdim):
        c0 = x2_by_e[ei][0]
        bit = 1 << c0
        p = next((i for i in range(r2, len(C)) if C[i] & bit), None)
        if p is None:
            _fail("missing fundamental cycle pivot %d" % ei)
        C[r2], C[p] = C[p], C[r2]
        cr = C[r2]
        for i in range(len(C)):
            if i != r2 and (C[i] & bit):
                C[i] ^= cr
        r2 += 1

    q_rows = C[:qdim]
    kstar_rows = C[qdim:]

    # Verify exact fundamental cycle basis & exact X1u == X1v symmetry
    for row in kstar_rows:
        for ei in range(len(km_edges)):
            if (row >> x2_by_e[ei][0]) & 1:
                _fail("kstar row has nonzero X2 support")
    for ei, (a, b) in enumerate(km1_edges):
        supp = [ej for ej in range(len(km_edges)) if (q_rows[ei] >> x2_by_e[ej][0]) & 1]
        if supp != [ei, qdim + a, qdim + b]:
            _fail("unexpected fundamental cycle support")

    e_to_idx = {e: i for i, e in enumerate(edges)}
    X1v_aligned = []
    for c in X1u:
        e1, e2 = edges[pairs[c][0]], edges[pairs[c][1]]
        ne1 = tuple(sorted((v_v if x == u_v else x) for x in e1))
        ne2 = tuple(sorted((v_v if x == u_v else x) for x in e2))
        a, b = e_to_idx[ne1], e_to_idx[ne2]
        X1v_aligned.append(pidx[(a, b) if a < b else (b, a)])
    for row in q_rows + kstar_rows:
        for cu, cv in zip(X1u, X1v_aligned):
            if ((row >> cu) & 1) != ((row >> cv) & 1):
                _fail("X1u != X1v asymmetry detected")

    c_diag = sum((((_popcount(q_rows[rr] & r0)) & 1) << rr) for rr in range(qdim))
    if c_diag != (1 << qdim) - 1:
        _fail("unexpected c_diag != all-1s")
    col_q = [sum(((q_rows[rr] >> c) & 1) << rr for rr in range(qdim)) for c in X1u]
    h1_x = [sum(((row >> c) & 1) << j for j, c in enumerate(X1u)) for row in kstar_rows]

    # Exact cuts of K_M (fixing vertex M-1 on side 0 => 2^{M-1} cuts, reduced to <= half by symmetry)
    cuts = []
    for msk in range(1 << (M - 1)):
        pc = _popcount(msk)
        cm = 0
        for ei, (a, b) in enumerate(km1_edges):
            if ((msk >> a) & 1) != ((msk >> b) & 1):
                cm |= 1 << ei
        cuts.append((cm, pc))
    return qdim, c_diag, col_q, h1_x, cuts


def _verify_qk_witness(label, l, m, n, qs, masks, shifts, exp_d, check_vandermonde=True):
    """From-scratch exact verification of a Q_k barrier witness and all its subset/Vandermonde bounds."""
    qdim, c_diag, col_q, h1_x, cuts = _build_klm2_parity_system(l, m)
    M = l + m
    edges_n = list(itertools.combinations(range(n), 2))
    eidx = {e: i for i, e in enumerate(edges_n)}

    # 1. Verify all pair K_star bitmasks satisfy h1_x == 0 and col_q(z) == q_i ^ q_j, and exact cut distances!
    d_list = []
    w_list = []
    for idx, (i, j) in enumerate(edges_n):
        qt = qs[i] ^ qs[j]
        z = masks[idx]
        for h in h1_x:
            if (_popcount(h & z) & 1) != 0:
                _fail("%s pair (%d,%d) failed K_star parity h1_x" % (label, i, j))
        q_got = 0
        mm = z
        while mm:
            lb = mm & -mm
            q_got ^= col_q[lb.bit_length() - 1]
            mm ^= lb
        if q_got != qt:
            _fail("%s pair (%d,%d) col_q mismatch" % (label, i, j))
        qd = qt ^ c_diag
        d_raw = min(pc + _popcount(qd ^ cm) for cm, pc in cuts)
        d_p = max(1, d_raw)
        d_list.append(d_p)
        w_list.append(_popcount(z))

    if d_list != exp_d:
        _fail("%s exact Q_%d distances mismatch: %s != %s" % (label, qdim, d_list, exp_d))

    X2 = sum(d_list)
    H_target = H_fn(l, m, n)

    # 2. Verify every shift (X0, w_vec) against ALL pair weights, ALL 2^n - n - 1 proper subsets,
    #    ALL Zarankiewicz Z(M, k) bounds, and ALL Vandermonde A u B deletions!
    for X0, w_vec in shifts:
        X1 = sum(w_vec)
        cr = X0 + X1 + X2
        if cr != H_target - 1:
            _fail("%s shift X0=%d cr=%d != H-1=%d" % (label, X0, cr, H_target - 1))
        for idx, (i, j) in enumerate(edges_n):
            if w_list[idx] > w_vec[i] + w_vec[j]:
                _fail("%s shift X0=%d pair (%d,%d) weight %d > %d" % (label, X0, i, j, w_list[idx], w_vec[i] + w_vec[j]))
        # Check every subset S of size 1 <= k <= n:
        #   - k < n: X0 + X1(S) + X2(S) >= H(l, m, k) AND X2(S) >= Z(M, k)
        #   - k == n: X2 >= Z(M, n)
        for k in range(1, n + 1):
            H_k = H_fn(l, m, k)
            Z_k = Z_fn(M, k)
            for S in itertools.combinations(range(n), k):
                xs = sum(w_vec[u] for u in S)
                ds = sum(d_list[eidx[(u, v)]] for u, v in itertools.combinations(S, 2))
                if ds < Z_k:
                    _fail("%s shift X0=%d failed Z(%d,%d) on %s: %d < %d" % (label, X0, M, k, S, ds, Z_k))
                if k < n and X0 + xs + ds < H_k:
                    _fail("%s shift X0=%d failed H(%d,%d,%d) on %s: %d < %d" % (label, X0, l, m, k, S, X0 + xs + ds, H_k))

        # Vandermonde A u B deletions (r = 1, 2, 3 vertices deleted from A u B)
        if check_vandermonde:
            for r_del in (1, 2, 3):
                # Each X0 pair uses 4 core vertices -> survives in C(M-4, r_del) deletions
                # Each X1 pair uses 3 core vertices -> survives in C(M-3, r_del) deletions
                # Each X2 pair uses 2 core vertices -> survives in C(M-2, r_del) deletions
                def comb(a_v, b_v):
                    if b_v < 0 or b_v > a_v:
                        return 0
                    num = 1
                    den = 1
                    for t in range(b_v):
                        num *= a_v - t
                        den *= t + 1
                    return _div_exact(num, den)

                lhs = comb(M - 4, r_del) * X0 + comb(M - 3, r_del) * X1 + comb(M - 2, r_del) * X2
                rhs = 0
                for da in range(r_del + 1):
                    db = r_del - da
                    if da > l or db > m:
                        continue
                    ways = comb(l, da) * comb(m, db)
                    if l - da == 0:
                        sub_lb = Z_fn(m - db, n)
                    elif m - db == 0:
                        sub_lb = Z_fn(l - da, n)
                    else:
                        sub_lb = H_fn(l - da, m - db, n)
                    rhs += ways * sub_lb
                if lhs < rhs:
                    _fail("%s shift X0=%d failed Vandermonde r=%d: %d < %d" % (label, X0, r_del, lhs, rhs))

    return qdim, w_list, d_list


def verify_section4():
    t0 = time.monotonic_ns()
    print("=" * 88)
    print("SECTION 4: UNIFIED ONE-HEAVY-ANTIPODAL-STAR Q_k BARRIER (K_{4,5,5} & K_{3,5,6})")
    print("=" * 88)

    # 4A. K_{4,5,5} = 136 Axis C (K_{4,5} core + 5 stars, Q_{28})
    qs_455 = (0x0, 0x69A, 0xC201A, 0x2CDE680, 0xFF7BBF5)
    masks_455 = (
        0x7C000000007C1800000081,
        0x42100000000002087C1800000204,
        0x22002C00040602024900028010000048160,
        0x820C04002C0360020280C004040002B000,
        0x4210007C00000208000000000285,
        0x22002C000406001000241C0200122400014,
        0x820C04002C000480017003600008050060,
        0x20C300040640024900020000922400011,
        0x801C024003C0000020200C00020182400E1,
        0x800008201080C60A20000CC63058A00007,
    )
    shifts_455 = (
        (16, (7, 7, 7, 14, 16)),
        (15, (7, 7, 7, 14, 17)),
        (14, (8, 8, 8, 13, 16)),
    )
    exp_d_455 = [10, 10, 6, 5, 10, 6, 5, 6, 5, 5]
    _, w455, d455 = _verify_qk_witness("K_{4,5,5} Axis C", 4, 5, 5, qs_455, masks_455, shifts_455, exp_d_455)
    print(
        "  [4A] K_{4,5,5} Axis C (Q_{28}, H=136): X_0 in {16, 15, 14}, obj=135 < 136 | "
        "10/10 K_star masks verified (wt=%s), d=%s (sum=68), all 16 K_5 + Vandermonde PASS!"
        % (w455, d455)
    )

    # 4B. K_{3,5,6} = 127 Axis C (K_{3,5} core + 6 stars, Q_{21})
    qs_356C = (0x0, 0x19CD, 0x2AD6, 0x4CE6, 0x773B, 0x1FF739)
    masks_356C = (
        0x18C60421800000082,
        0x2A870800000000140001001,
        0x186A9000000000240040001,
        0x221000010004618620,
        0x2030A80045140010C42181,
        0xC0004200024908230,
        0x140080200014224428,
        0x9561800000000481000040,
        0x2520110103943000A4420,
        0x1800840063000C3000,
        0x83414AA002002000,
        0x2521C1049110004603200,
        0x10818C6C002080000,
        0x6281C09009100060D8400,
        0x1218400222CAAA0000308,
    )
    shifts_356C = ((10, (6, 6, 6, 6, 6, 13)),)
    exp_d_356C = [5, 5, 5, 5, 5, 5, 5, 5, 5, 7, 5, 3, 5, 3, 5]
    _, w356C, d356C = _verify_qk_witness("K_{3,5,6} Axis C", 3, 5, 6, qs_356C, masks_356C, shifts_356C, exp_d_356C)

    # Verify triple-type floors on K_{3,5,6} Axis C: all (6,6,6) triples >= 15 and all (6,6,13) triples >= 13
    edges6 = list(itertools.combinations(range(6), 2))
    eidx6 = {e: i for i, e in enumerate(edges6)}
    tri_666 = []
    tri_6613 = []
    for T in itertools.combinations(range(6), 3):
        tsum = sum(d356C[eidx6[(u, v)]] for u, v in itertools.combinations(T, 2))
        if 5 in T:
            tri_6613.append(tsum)
        else:
            tri_666.append(tsum)
    if min(tri_666) < 15 or min(tri_6613) < 13:
        _fail("K_{3,5,6} Axis C triple floor mismatch: min(6,6,6)=%d min(6,6,13)=%d" % (min(tri_666), min(tri_6613)))
    print(
        "  [4B] K_{3,5,6} Axis C (Q_{21}, H=127): X_0=10, w=(6,6,6,6,6,13), obj=126 < 127 | "
        "15/15 K_star masks verified (wt=%s), sum_d=73, all 42 K_6 + Vandermonde PASS! "
        "(min triple-sum (6,6,6)=%d>=15, (6,6,13)=%d>=13)"
        % (w356C, min(tri_666), min(tri_6613))
    )

    # 4C. K_{3,5,6} = 127 Axis B (K_{3,6} core + 5 odd stars, Q_{28})
    qs_356B = (0x0, 0x31D, 0x555, 0x924, 0xFFFFEA0)
    masks_356B = (
        0xC0000000007E00000000081,
        0x140000000015A80000004001,
        0x240000000009240000200001,
        0x28500902500A0900042000A8140126,
        0x180000000012480000004080,
        0x28000000000EC40000200080,
        0x20432200008CC10080C0020244CA200,
        0x30000000001C8C0000204000,
        0x22544000006080238180020A5510100,
        0x31300400304001001D0802443408500,
    )
    shifts_356B = ((11, (5, 5, 5, 5, 19)),)
    exp_d_356B = [10, 10, 12, 3, 12, 10, 3, 10, 3, 3]
    _, w356B, d356B = _verify_qk_witness("K_{3,5,6} Axis B", 3, 6, 5, qs_356B, masks_356B, shifts_356B, exp_d_356B)
    if 11 + 5 <= H_fn(3, 6, 1):
        _fail("expected K_{3,5,6} Axis B witness to be strictly non-tight on H(3,6,1)=15")
    print(
        "  [4C] K_{3,5,6} Axis B (Q_{28}, H=127): X_0=11, w=(5,5,5,5,19), obj=126 < 127 | "
        "10/10 K_star masks verified (wt=%s), d=%s (sum=76), all 16 K_5 + Vandermonde PASS! "
        "(X_0+w_0=16 > H(3,6,1)=15)"
        % (w356B, d356B)
    )
    print("  [PASS] Section 4 verified in %s\n" % fmt_ms(t0))


def main():
    t_all = time.monotonic_ns()
    verify_section1()
    verify_section2()
    verify_section3()
    verify_section4()
    print("=" * 88)
    print("ALL 4 CATEGORY VIII BARRIER SECTIONS PASSED 100%% IN %s" % fmt_ms(t_all))
    print("=" * 88)


if __name__ == "__main__":
    main()
