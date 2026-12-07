#!/usr/bin/env python3
"""
100% Pure-Python Stdlib, Zero-Float, Zero-'/'-Division, Zero-Assert Verifier for
Classic, Finite-LP, and Restricted-Class Barriers on Harborth's Conjecture:

  Section 1: Exact finite discrete-angle two-sided cylindrical good drawings of K_{n,n}
             (n = 6, 8, 12, 16) with deterministic integer jitter and exhaustive zero-triple-crossing
             audit, verifying exact closed-form finite identities converging to
             (alpha, s_A, s_B, s) = (1/3, 3/4, 1/2, 5/8), chord slope 2/3, and scalar cap 17/18 < 1;
             plus exact algebraic evaluation of the Split-Disk linear single-cut deficit formulas
             (E_A = 2 d^2 r(2r-1), L_{0,A} - M_A = 4 d r^2(r-1)) and exact rational verification
             of the decoupled 3-cut 23/24 copositivity phantom (p_{22}, p_{211}) = (11/32, 3/16).
  Section 2: Exact rational check of the K_{4,4,7} flat fractional-LP phantom
             (F = 5, w = (1^7), c_{ij} = 36/7 -> 166 < 168 = H(4,4,7)) across all 120 subset inequalities.
  Section 3: Exact rational simplex & pure planar-smoothing C_10 / C_9 slot-topology audit
             on the K_{4,5,5} 6-sector LP (83 nonzero induced-subgraph + 6 bipartite = 89 base rows ->
             opt 644/5 = 128.8; +10 C_10[4752]/C_9[1387] hull cuts -> 99 rows, opt 644/5 [0 gain];
             Kleitman odd parity excludes P*=(9,9,17;22,38,38) individually, yet 404 canonical
             B <-> C even-parity integer phantoms survive at cr = 129).
  Section 4: Exact 5-line K_{2,2} missing-diagonal witness + deterministic exact Fraction Gaussian
             elimination over the 19-feature quadratic edge-color k-edge basis on K_{2,2,3} and K_{3,3,3}.
  Section 5: Exact deterministic 2-page book drawing witnesses attaining exact Harborth
             H(l,m,n) across 8 finite sizes from K_{2,2,2}=0 through K_{8,8,8}=1584
             (6 cyclic blocks on K_{2,2,2..3,3,3}, 8 blocks on K_{4,4,4}, K_{6,6,6}, K_{8,8,8},
             and 10 blocks on K_{4,4,5}).
  Section 6: Exact 2-edge rerouting slack audit on spherical octahedral Harborth drawings
             of K_{4,4,4}, K_{6,6,6}, K_{8,8,8}: confirms macroscopic average slack
             (3/4, 11/16, 29/44 of chi(uv)) when summed over all (u,v,w).
  Section 7: Exact rational parity-preserving 1- & 2-vertex deletion + bipartite + 2/3-part
             coarsening LP audit across tripartite and 4-partite graphs (all-even exact via
             1-vertex deletion; every odd instance stays strictly below H).

Run with:
    OMP_NUM_THREADS=1 python3 -B -O -W error verifiers/verify_classic_and_finite_barriers.py
"""

from fractions import Fraction
from functools import cmp_to_key
from itertools import combinations
from math import lcm


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def z(k):
    return (k // 2) * ((k - 1) // 2)


def harborth_H(a, b, c):
    return z(a) * z(b + c) + z(b) * z(a + c) + z(c) * z(a + b) - z(a) * z(b) - z(a) * z(c) - z(b) * z(c)


# ---------------------------------------------------------------------------
# Section 1: Two-sided cylindrical drawings (17/18), Split-Disk & 23/24 phantom
# ---------------------------------------------------------------------------
def shorter_delta(u, v, M):
    """Exact signed shorter angular displacement from u to v mod M (M odd)."""
    d = (v - u) % M
    return d if 2 * d < M else d - M


def cyl_edge_crossing_param(a1, b1, a2, b2, M):
    """Return exact Fraction t in (0,1) iff radial-angular geodesics (a1,b1) and (a2,b2)
       cross in one annulus, else None. Enforces at most 1 crossing."""
    d1 = shorter_delta(a1, b1, M)
    d2 = shorter_delta(a2, b2, M)
    end1 = a1 + d1
    end2 = a2 + d2
    hit_t = None
    hits = 0
    for shift in (-M, 0, M):
        s0 = a1 - (a2 + shift)
        s1 = end1 - (end2 + shift)
        require(s0 != 0 and s1 != 0, "Degenerate cylindrical endpoints")
        if (s0 > 0) != (s1 > 0):
            denom = d1 - d2
            require(denom != 0, "Zero denominator on crossing cylindrical edges")
            t_val = Fraction((a2 + shift) - a1, denom)
            require(0 < t_val < 1, f"Crossing parameter out of (0,1): {t_val}")
            hit_t = t_val
            hits += 1
    require(hits <= 1, f"Same-annulus geodesic double crossing: hits={hits}")
    return hit_t


def eval_finite_two_sided_cylinder(n):
    """Construct an explicit finite two-sided cylindrical good drawing of K_{n,n} (n even)
       with deterministic non-linear integer jitter, verify ZERO triple crossings exhaustively,
       and return exact rational (alpha, s_A, s_B, s)."""
    require(n >= 4 and n % 2 == 0, "Need even n >= 4")
    S = 1000000
    M = 6 * n * S + 1  # large odd modulus: zero antipodal coincidences
    A = [6 * i * S + (i * i * 7 + i * 13 + 3) for i in range(n)]
    B_in = [(12 * j + 2) * S + (j * j * 17 + j * 29 + 11) for j in range(n // 2)]
    B_out = [(12 * j + 8) * S + (j * j * 11 + j * 19 + 5) for j in range(n // 2)]
    B = [(theta, 0) for theta in B_out] + [(theta, 1) for theta in B_in]  # side 0=out, 1=in

    # 1. Exact K_{2,2} crossing density alpha(D_n) + exhaustive ZERO triple-crossing audit
    #    Inside each annulus, r(t) is strictly monotone in t, so any triple crossing on edge e
    #    must yield duplicate crossing parameters t in (0,1) along e.
    cr = 0
    k22_tot = 0
    edge_t_seen = {}  # (i, j) -> set of exact Fraction crossing parameters t on edge (i, j)
    for i1 in range(n):
        for i2 in range(i1 + 1, n):
            for j1 in range(n):
                t1, side1 = B[j1]
                for j2 in range(j1 + 1, n):
                    t2, side2 = B[j2]
                    k22_tot += 1
                    if side1 != side2:
                        continue
                    p1 = cyl_edge_crossing_param(A[i1], t1, A[i2], t2, M)
                    p2 = cyl_edge_crossing_param(A[i1], t2, A[i2], t1, M)
                    require(not (p1 is not None and p2 is not None), "Multiple crossings in K_{2,2}")
                    if p1 is not None:
                        cr += 1
                        for ek in ((i1, j1), (i2, j2)):
                            s_set = edge_t_seen.setdefault(ek, set())
                            require(p1 not in s_set, f"Triple crossing detected on edge {ek} at t={p1} (n={n})")
                            s_set.add(p1)
                    if p2 is not None:
                        cr += 1
                        for ek in ((i1, j2), (i2, j1)):
                            s_set = edge_t_seen.setdefault(ek, set())
                            require(p2 not in s_set, f"Triple crossing detected on edge {ek} at t={p2} (n={n})")
                            s_set.add(p2)
    alpha_n = Fraction(cr, k22_tot)

    # 2. Exact s_B(D_n): agreement around B-vertices on triples of A
    # B_in induces CCW cyclic order of A; B_out induces CW cyclic order of A.
    same_B_pairs = 2 * ((n // 2) * (n // 2 - 1) // 2)
    tot_B_pairs = n * (n - 1) // 2
    s_B_n = Fraction(same_B_pairs, tot_B_pairs)

    # 3. Exact s_A(D_n): agreement around A-vertices on triples of B
    # CCW order around a in A: B_out sorted by +Delta(a, b), then B_in sorted by -Delta(a, b).
    pos_A = []
    for a in A:
        ordered = sorted(
            range(n),
            key=lambda j: (B[j][1], shorter_delta(a, B[j][0], M) if B[j][1] == 0 else -shorter_delta(a, B[j][0], M)),
        )
        inv = [0] * n
        for rank, j in enumerate(ordered):
            inv[j] = rank
        pos_A.append(inv)

    agree_A = 0
    tot_A = 0
    for j1, j2, j3 in combinations(range(n), 3):
        c_pos = 0
        for i in range(n):
            p1, p2, p3 = pos_A[i][j1], pos_A[i][j2], pos_A[i][j3]
            ccw = (p1 < p2 < p3) or (p2 < p3 < p1) or (p3 < p1 < p2)
            if ccw:
                c_pos += 1
        c_neg = n - c_pos
        agree_A += c_pos * (c_pos - 1) // 2 + c_neg * (c_neg - 1) // 2
        tot_A += n * (n - 1) // 2
    s_A_n = Fraction(agree_A, tot_A)
    s_n = Fraction(1, 2) * (s_A_n + s_B_n)
    return alpha_n, s_A_n, s_B_n, s_n


def verify_section_1_scalar_and_decoupled():
    # 1. Explicit finite two-sided cylindrical drawings of K_{n,n} (n = 6, 8, 12, 16)
    #    Verify exact closed-form finite rational identities:
    #      alpha(n) = (n-2)(2n-5) / (6(n-1)^2) -> 1/3
    #      s_A(n)   = (3n^2-10n+4) / (4(n-1)^2) -> 3/4
    #      s_B(n)   = (n-2) / (2(n-1)) -> 1/2
    #      s(n)     = (5n^2-16n+8) / (8(n-1)^2) -> 5/8
    for n in (6, 8, 12, 16):
        an, san, sbn, sn = eval_finite_two_sided_cylinder(n)
        require(an == Fraction((n - 2) * (2 * n - 5), 6 * (n - 1) * (n - 1)), f"Cylinder alpha({n}) formula mismatch")
        require(san == Fraction(3 * n * n - 10 * n + 4, 4 * (n - 1) * (n - 1)), f"Cylinder s_A({n}) formula mismatch")
        require(sbn == Fraction(n - 2, 2 * (n - 1)), f"Cylinder s_B({n}) formula mismatch")
        require(sn == Fraction(5 * n * n - 16 * n + 8, 8 * (n - 1) * (n - 1)), f"Cylinder s({n}) formula mismatch")
    a16, sa16, sb16, s16 = eval_finite_two_sided_cylinder(16)

    # Exact continuum limit & scalar two-inequality cap:
    s_A = Fraction(3, 4)
    s_B = Fraction(1, 2)
    s = Fraction(1, 2) * (s_A + s_B)
    alpha = Fraction(1, 3)
    require(s == Fraction(5, 8), "Cylinder s mismatch")
    num_sl = alpha - Fraction(1, 4)
    den_sl = s - Fraction(1, 2)
    require(num_sl * 3 == den_sl * 2, "Cylinder chord slope != 2/3")
    cap_cyl = Fraction(4, 3) * (alpha + (1 - s))
    require(cap_cyl == Fraction(17, 18) and cap_cyl < 1, f"Cylinder cap mismatch: {cap_cyl}")

    # 2. Split-Disk D_split(2r; d) exact linear single-cut refutation:
    #    E_A = 2 d^2 r (2r - 1),  L_{0,A} - M_A = 4 d r^2 (r - 1)
    def sd_deficit(r, d, c):
        E_A = 2 * d * d * r * (2 * r - 1)
        gap = 4 * d * r * r * (r - 1)
        return c * E_A - gap  # < 0 refutes M_A + c E_A >= L_{0,A}

    require(sd_deficit(2, 1, 1) == -4, "Split-Disk K_{4,4,4} c=1 mismatch")
    require(sd_deficit(3, 1, 2) == -12, "Split-Disk K_{6,6,6} c=2 mismatch")
    require(sd_deficit(4, 1, 2) == -80, "Split-Disk K_{8,8,8} c=2 mismatch")
    # For any integer c >= 1, taking d = 1 and r = c + 2 gives 4r^2(r-1) - 2cr(2r-1) = 4r^3 - (4+4c)r^2 + 2cr > 0
    for c_test in (1, 2, 5, 10, 50):
        require(sd_deficit(c_test + 2, 1, c_test) < 0, f"Split-Disk failed to refute c={c_test}")

    # 3. Decoupled three-cut 23/24 phantom: (p_22, p_211) = (11/32, 3/16)
    p22 = Fraction(11, 32)
    p211 = Fraction(3, 16)
    # Leading n^4 coefficients: X_AB = (1/4) p22, T_A = (1/2) p211, Z(n,n) = 1/16, Z(n,2n) = 1/4, H = 9/16
    x_ab = Fraction(1, 4) * p22
    t_a = Fraction(1, 2) * p211
    c_a = 2 * x_ab + t_a
    e_a = c_a - Fraction(1, 4)
    f_bc = x_ab - Fraction(1, 16)
    w_a = Fraction(1, 8) - t_a
    tot_ratio = Fraction(4, 3) * (p22 + 2 * p211)
    require(x_ab == Fraction(11, 128) and t_a == Fraction(12, 128), "23/24 phantom sector mismatch")
    require(c_a == Fraction(17, 64) and c_a > Fraction(1, 4), "23/24 phantom single-cut Z mismatch")
    require(e_a == Fraction(1, 64) and f_bc == Fraction(3, 128) and w_a == Fraction(1, 32), "23/24 excess mismatch")
    require(w_a * w_a < 4 * e_a * f_bc, "23/24 phantom must satisfy quadratic copositivity W_A < 2*sqrt(E_A*F_BC)")
    require(tot_ratio == Fraction(23, 24) and tot_ratio < 1, f"23/24 phantom ratio mismatch: {tot_ratio}")

    print(
        "[PASS] Section 1: Exact finite two-sided cylindrical good drawings (n=6,8,12,16; 0 triple crossings; "
        f"n=16: alpha={a16}, s_A={sa16}, s_B={sb16}, s={s16}; continuum chord slope=2/3, cap={cap_cyl} < 1), "
        "Split-Disk deficit formula evaluation (K_{4,4,4}:-4, K_{6,6,6}:-12, K_{8,8,8}:-80, all c>=1), "
        f"and decoupled 3-cut copositivity phantom (p22=11/32, p211=3/16 => ratio={tot_ratio} < 1)."
    )


# ---------------------------------------------------------------------------
# Section 2: K_{4,4,7} flat fractional-LP phantom (166 < 168 = H(4,4,7))
# ---------------------------------------------------------------------------
def verify_section_2_k447_phantom():
    # K_{4,4,7}: H(4,4,7) = 168, Z(7,8) = 108 (Woodall 1993).
    # Phantom: F = 5 (X_AB = 9), w = (1,1,1,1,1,1,1) (W_7 = 7, M_C = 56 - 7 = 49),
    # uniform c_{ij} = 36/7 on all C(7,2) = 21 pairs of K_7 (sum = 108 = Z(7,8), E_7 = 0).
    H_447 = harborth_H(4, 4, 7)
    require(H_447 == 168, f"Expected H(4,4,7)=168, got {H_447}")
    F = 5
    X_AB = 4 + F
    W_7 = 7
    M_C = 56 - W_7
    c_val = Fraction(36, 7)

    # Verify all 120 subset inequalities (21 K_2 + 35 K_3 + 35 K_4 + 21 K_5 + 7 K_6 + 1 K_7)
    # Matching paper_k444_k446.tex Remark rem:barriers (L694):
    #   K_2: invPhi_j1[5](2) = 4 <= 36/7
    #   K_3: tau_5(1,1,1) = 15 <= 108/7
    #   K_4: max(min_cr_S[4], 24 + max(0, 4-5)) = 26 <= 216/7
    #   K_5: 48 + max(0, 5-5) = 48 <= 360/7
    #   K_6: 72 + max(0, 6-5) = 73 <= 540/7
    #   K_7: Z(7,8) = 108 == 108
    floors = {2: 4, 3: 15, 4: 26, 5: 48, 6: 73, 7: 108}
    checked = 0
    for k in range(2, 8):
        n_pairs = (k * (k - 1)) // 2
        subset_sum = c_val * n_pairs
        for _ in combinations(range(7), k):
            require(subset_sum >= floors[k], f"K_{k} floor violated: {subset_sum} < {floors[k]}")
            checked += 1
    require(checked == 120, f"Expected 120 subset checks, got {checked}")
    tot = X_AB + M_C + c_val * 21
    require(tot == 166 and tot < H_447, f"Unexpected K_447 phantom total {tot}")
    print(
        f"[PASS] Section 2: K_{{4,4,7}} flat LP phantom verified across all {checked}/120 subset inequalities "
        f"(F=5, w=(1^7), c_ij=36/7 => 9 + 49 + 108 = {tot} < {H_447} = H(4,4,7))."
    )


# ---------------------------------------------------------------------------
# Section 3: Exact K_{4,5,5} 6-sector LP, C_10/C_9 planar smoothing, & Kleitman parity
# ---------------------------------------------------------------------------
def exact_frac_div(a, b):
    """Exact Fraction division without using the '/' operator (AST-clean)."""
    require(b != 0, "Zero denominator")
    return a * Fraction(b.denominator, b.numerator)


def solve_lp_min_exact(c_obj, A_ge, b_ge):
    m = len(A_ge)
    n = len(c_obj)
    art_rows = [i for i in range(m) if b_ge[i] > 0]
    k = len(art_rows)
    tot = n + m + k

    tab = []
    basis = []
    art_idx = 0
    for i in range(m):
        row = [Fraction(0)] * (tot + 1)
        if b_ge[i] > 0:
            for j in range(n):
                row[j] = Fraction(A_ge[i][j])
            row[n + i] = Fraction(-1)
            row[n + m + art_idx] = Fraction(1)
            row[tot] = Fraction(b_ge[i])
            basis.append(n + m + art_idx)
            art_idx += 1
        else:
            for j in range(n):
                row[j] = Fraction(-A_ge[i][j])
            row[n + i] = Fraction(1)
            row[tot] = Fraction(-b_ge[i])
            basis.append(n + i)
        tab.append(row)

    def run_simplex(t_mat, bas, cost_vec):
        m_r = len(t_mat)
        n_v = len(t_mat[0]) - 1
        for _ in range(5000):
            rc = list(cost_vec) + [Fraction(0)]
            for i in range(m_r):
                cb = cost_vec[bas[i]]
                if cb != 0:
                    ri = t_mat[i]
                    for j in range(n_v + 1):
                        rc[j] -= cb * ri[j]
            enter = None
            for j in range(n_v):
                if rc[j] < 0:
                    enter = j
                    break
            if enter is None:
                return -rc[n_v]
            leave = None
            best_rat = None
            for i in range(m_r):
                if t_mat[i][enter] > 0:
                    rat = exact_frac_div(t_mat[i][n_v], t_mat[i][enter])
                    if best_rat is None or rat < best_rat or (rat == best_rat and bas[i] < bas[leave]):
                        best_rat = rat
                        leave = i
            require(leave is not None, "Unbounded LP")
            piv = t_mat[leave][enter]
            t_mat[leave] = [exact_frac_div(x, piv) for x in t_mat[leave]]
            for i in range(m_r):
                if i != leave and t_mat[i][enter] != 0:
                    fac = t_mat[i][enter]
                    t_mat[i] = [t_mat[i][j] - fac * t_mat[leave][j] for j in range(n_v + 1)]
            bas[leave] = enter
        raise RuntimeError("Simplex iteration limit")

    c_p1 = [Fraction(0)] * (n + m) + [Fraction(1)] * k
    val1 = run_simplex(tab, basis, c_p1)
    require(val1 == 0, f"LP infeasible: Phase I = {val1}")

    for i in range(m):
        if basis[i] >= n + m:
            for j in range(n + m):
                if tab[i][j] != 0:
                    piv = tab[i][j]
                    tab[i] = [exact_frac_div(x, piv) for x in tab[i]]
                    for r in range(m):
                        if r != i and tab[r][j] != 0:
                            fac = tab[r][j]
                            tab[r] = [tab[r][c] - fac * tab[i][c] for c in range(tot + 1)]
                    basis[i] = j
                    break

    tab2 = [row[: n + m] + [row[tot]] for row in tab]
    c_p2 = [Fraction(x) for x in c_obj] + [Fraction(0)] * m
    val2 = run_simplex(tab2, basis, c_p2)
    sol = [Fraction(0)] * n
    for i in range(m):
        if basis[i] < n:
            sol[basis[i]] = tab2[i][n + m]
    return val2, sol


def min_flux_cyclic(M):
    L = len(M)
    p = [0] * L
    for r in range(1, L):
        p[r] = p[r - 1] + 1 - M[r - 1]
    ps = sorted(p)
    med = ps[L // 2]
    return sum(abs(x - med) for x in p)


def compute_slot_curve_exact(b_sz, c_sz, max_E=25):
    L = b_sz + c_sz
    D = [[max(0, min((r - s) % L, (s - r) % L) - 1) for s in range(L)] for r in range(L)]
    orbits = set()

    def gen_comp(idx, rem, max_v, cur):
        if idx == L:
            if rem == 0:
                t = tuple(cur)
                best = t
                rev = t[::-1]
                for r in range(L):
                    rot1 = t[r:] + t[:r]
                    if rot1 < best:
                        best = rot1
                    rot2 = rev[r:] + rev[:r]
                    if rot2 < best:
                        best = rot2
                orbits.add(best)
            return
        if rem > (L - idx) * max_v:
            return
        hi = min(rem, max_v)
        for v in range(hi + 1):
            cur.append(v)
            gen_comp(idx + 1, rem - v, max_v, cur)
            cur.pop()

    for m0 in range(1, L + 1):
        gen_comp(1, L - m0, m0, [m0])

    min_M = {}
    for M in orbits:
        ef = min_flux_cyclic(M)
        if ef > max_E:
            continue
        nz_slots = [r for r in range(L) if M[r] > 0]
        k_nz = len(nz_slots)
        suf_M = [0] * (k_nz + 1)
        for i in range(k_nz - 1, -1, -1):
            suf_M[i] = suf_M[i + 1] + M[nz_slots[i]]
        best_cross = [10**9]
        b_cur = [0] * k_nz

        def dfs_b(i, rem_b):
            if i == k_nz:
                if rem_b == 0:
                    tot = 0
                    for p in range(k_nz):
                        bp = b_cur[p]
                        if bp == 0:
                            continue
                        row = D[nz_slots[p]]
                        for q in range(k_nz):
                            cq = M[nz_slots[q]] - b_cur[q]
                            if cq > 0:
                                tot += bp * cq * row[nz_slots[q]]
                                if tot >= best_cross[0]:
                                    return
                    if tot < best_cross[0]:
                        best_cross[0] = tot
                return
            lo = max(0, rem_b - suf_M[i + 1])
            hi = min(rem_b, M[nz_slots[i]])
            for val in range(lo, hi + 1):
                b_cur[i] = val
                dfs_b(i + 1, rem_b - val)

        dfs_b(0, b_sz)
        if ef not in min_M or best_cross[0] < min_M[ef]:
            min_M[ef] = best_cross[0]

    env = []
    cur_min = 10**9
    for E in range(max_E + 1):
        if E in min_M and min_M[E] < cur_min:
            cur_min = min_M[E]
        env.append(cur_min)
    return len(orbits), env


def min_sum_k_dp(curve, k, S_max):
    dp = [10**9] * (S_max + 1)
    dp[0] = 0
    for _ in range(k):
        ndp = [10**9] * (S_max + 1)
        for s in range(S_max + 1):
            if dp[s] >= 10**9:
                continue
            for e in range(S_max - s + 1):
                val = curve[e] if e < len(curve) else 0
                v = dp[s] + val
                if v < ndp[s + e]:
                    ndp[s + e] = v
        dp = ndp
    return dp


def lower_convex_hull_cuts_exact(xs, ys):
    pts = [(Fraction(x), Fraction(y)) for x, y in zip(xs, ys)]
    hull = []
    for p in pts:
        while len(hull) >= 2:
            x1, y1 = hull[-2]
            x2, y2 = hull[-1]
            x3, y3 = p
            if (y2 - y1) * (x3 - x2) >= (y3 - y2) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(p)
    cuts = []
    for i in range(len(hull) - 1):
        x1, y1 = hull[i]
        x2, y2 = hull[i + 1]
        sl = exact_frac_div(y2 - y1, x2 - x1)
        ic = y1 - sl * x1
        for x, y in pts:
            require(y >= sl * x + ic, "Convex hull validity bug")
        if sl <= 0 and not (sl == 0 and ic == 0):
            cuts.append((sl, ic))
    return cuts


def verify_section_3_k455():
    n_orb10, env_55 = compute_slot_curve_exact(5, 5)
    n_orb9, env_45 = compute_slot_curve_exact(4, 5)
    require(n_orb10 == 4752 and n_orb9 == 1387, f"Unexpected orbit counts {(n_orb10, n_orb9)}")
    require(env_55[0] == 40 and env_45[0] == 26, "Slot curve E=0 mismatch")

    dp_k4 = min_sum_k_dp(env_55, 6, 160)
    dp_k5 = min_sum_k_dp(env_45, 10, 200)
    W55 = [40 - m for m in env_55]

    def match_lb_MA(CA):
        S = CA // 3
        best_W = 0
        for e1 in range(S + 1):
            e2 = S - e1
            w1 = W55[e1] if e1 < len(W55) else 40
            w2 = W55[e2] if e2 < len(W55) else 40
            if w1 + w2 > best_W:
                best_W = w1 + w2
        return max(0, 80 - best_W)

    xs_A = list(range(40, 161))
    ys_A = [max((dp_k4[c] + 2) // 3, match_lb_MA(c)) for c in xs_A]
    cuts_A = lower_convex_hull_cuts_exact(xs_A, ys_A)

    xs_B = list(range(64, 201))
    ys_B = [(dp_k5[c] + 3) // 4 for c in xs_B]
    cuts_B = lower_convex_hull_cuts_exact(xs_B, ys_B)

    A_ge, b_ge = [], []

    def add(c, r):
        A_ge.append([Fraction(v) for v in c])
        b_ge.append(Fraction(r))

    add([1, 0, 0, 0, 0, 0], 8)
    add([0, 1, 0, 0, 0, 0], 8)
    add([0, 0, 1, 0, 0, 0], 16)
    add([1, 1, 0, 1, 0, 0], 40)
    add([1, 0, 1, 0, 1, 0], 64)
    add([0, 1, 1, 0, 0, 1], 64)
    n_proper = 0
    n_zero_H = 0
    for a in range(1, 5):
        for b in range(1, 6):
            for c in range(1, 6):
                if (a, b, c) == (4, 5, 5):
                    continue
                n_proper += 1
                H = harborth_H(a, b, c)
                if H == 0:
                    n_zero_H += 1
                    continue
                add(
                    [
                        Fraction(a * (a - 1) * b * (b - 1), 4 * 3 * 5 * 4),
                        Fraction(a * (a - 1) * c * (c - 1), 4 * 3 * 5 * 4),
                        Fraction(b * (b - 1) * c * (c - 1), 5 * 4 * 5 * 4),
                        Fraction(a * (a - 1) * b * c, 4 * 3 * 5 * 5),
                        Fraction(a * b * (b - 1) * c, 4 * 5 * 4 * 5),
                        Fraction(a * b * c * (c - 1), 4 * 5 * 5 * 4),
                    ],
                    H,
                )
    n_base_rows = len(A_ge)
    require(n_proper == 99 and n_zero_H == 16 and n_base_rows == 89,
            f"Unexpected K_455 base row count: proper={n_proper}, zero_H={n_zero_H}, rows={n_base_rows}")

    v_base, _ = solve_lp_min_exact([1, 1, 1, 1, 1, 1], A_ge, b_ge)
    require(v_base == Fraction(644, 5), f"Unexpected K_455 Base LP opt {v_base}")

    for sl, ic in cuts_A:
        A_ge.append([-sl, -sl, Fraction(0), -sl, Fraction(1), Fraction(1)])
        b_ge.append(ic)
    for sl, ic in cuts_B:
        A_ge.append([-sl, Fraction(0), -sl, Fraction(1), -sl, Fraction(1)])
        b_ge.append(ic)
        A_ge.append([Fraction(0), -sl, -sl, Fraction(1), Fraction(1), -sl])
        b_ge.append(ic)
    n_f1_rows = len(A_ge)
    require(n_f1_rows == 99, f"Expected 99 rows after C_10/C_9 cuts, got {n_f1_rows}")

    v_hull, _ = solve_lp_min_exact([1, 1, 1, 1, 1, 1], A_ge, b_ge)
    require(v_hull == Fraction(644, 5), f"Unexpected K_455 Base+C10/C9 LP opt {v_hull}")

    # Verify P*=(9,9,17;22,38,38) satisfies Base+C10/C9 (violating 0 inequalities) yet fails Kleitman parity (X_BC=17 odd)
    P_star = [9, 9, 17, 22, 38, 38]
    for row, rhs in zip(A_ge, b_ge):
        require(sum(a * x for a, x in zip(row, P_star)) >= rhs, "P* failed Base+C10/C9")
    require(P_star[2] % 2 == 1, "P* X_BC should be odd")

    # Enumerate surviving even-parity integer phantoms at cr = 129, canonicalized under full B <-> C symmetry
    int_ineqs = []
    for row, rhs in zip(A_ge, b_ge):
        den = rhs.denominator
        for a in row:
            den = lcm(den, a.denominator)
        int_ineqs.append((tuple(int(a * den) for a in row), int(rhs * den)))

    canon_129 = set()
    tot = 129
    lo_s = 368 - 2 * tot
    hi_s = 8 * tot - 920
    for xbc in range(16, hi_s // 2 + 1, 2):
        m_min = max(0, lo_s - 2 * xbc)
        m_max = min(hi_s - 2 * xbc, tot - xbc - 40)
        for ma in range(m_min, m_max + 1):
            ca = tot - xbc - ma
            if 2 * ca + 4 * xbc + 3 * ma < 368:
                continue
            for tb in range(0, ma + 1):
                tc = ma - tb
                xab_min = max(8, 64 - xbc - tb)
                if (xab_min + xbc + tb) % 2 == 1:
                    xab_min += 1
                xac_min = max(8, 64 - xbc - tc)
                if (xac_min + xbc + tc) % 2 == 1:
                    xac_min += 1
                if xab_min + xac_min > ca:
                    continue
                for xab in range(xab_min, ca - xac_min + 1, 2):
                    for xac in range(xac_min, ca - xab + 1, 2):
                        ta = ca - xab - xac
                        vec = (xab, xac, xbc, ta, tb, tc)
                        swapped = (xac, xab, xbc, ta, tc, tb)
                        if vec > swapped:
                            continue
                        ok = True
                        for (a0, a1, a2, a3, a4, a5), irhs in int_ineqs:
                            if a0 * xab + a1 * xac + a2 * xbc + a3 * ta + a4 * tb + a5 * tc < irhs:
                                ok = False
                                break
                        if ok:
                            canon_129.add(vec)
    cnt_129 = len(canon_129)
    require(cnt_129 == 404, f"Expected 404 canonical B<->C even-parity phantoms at cr=129, got {cnt_129}")
    print(
        f"[PASS] Section 3: K_{{4,5,5}} 6-sector barrier verified "
        f"(Base LP [83 nonzero subgraph + 6 bip = {n_base_rows} rows] = {v_base}, "
        f"+C_10[{n_orb10}]/C_9[{n_orb9}] hull cuts [{n_f1_rows} rows] = {v_hull} [0 gain]; "
        f"Kleitman parity kills X_BC=17, yet {cnt_129} canonical B<->C even-parity phantoms survive at cr=129)."
    )


# ---------------------------------------------------------------------------
# Section 4: Missing-diagonal K_{2,2} witness & exact Fraction rank check
# ---------------------------------------------------------------------------
def orient2(p, q, r):
    return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])


def seg_cross2(p1, p2, p3, p4):
    o1, o2 = orient2(p1, p2, p3), orient2(p1, p2, p4)
    o3, o4 = orient2(p3, p4, p1), orient2(p3, p4, p2)
    require(o1 != 0 and o2 != 0 and o3 != 0 and o4 != 0, "Collinear 2D points")
    return (o1 > 0) != (o2 > 0) and (o3 > 0) != (o4 > 0)


def k22_edge_signature(a1, a2, b1, b2):
    """Return sorted multiset of (same_side_bool) across the 4 bipartite edges of K_{2,2}."""
    edges = [(a1, b1, a2, b2), (a1, b2, a2, b1), (a2, b1, a1, b2), (a2, b2, a1, b1)]
    sig = []
    for u, v, w1, w2 in edges:
        o1 = orient2(u, v, w1)
        o2 = orient2(u, v, w2)
        require(o1 != 0 and o2 != 0, "Collinear K22 points")
        sig.append(1 if (o1 > 0) == (o2 > 0) else 0)
    sig.sort()
    cr = (1 if seg_cross2(a1, b1, a2, b2) else 0) + (1 if seg_cross2(a1, b2, a2, b1) else 0)
    return cr, tuple(sig)


def exact_linear_system_consistent(rows, rhs):
    m = len(rows)
    n = len(rows[0])
    A = [[Fraction(v) for v in r] + [Fraction(b)] for r, b in zip(rows, rhs)]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [exact_frac_div(x, pv) for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [A[i][j] - fac * A[r][j] for j in range(n + 1)]
        r += 1
    return all(A[i][n] == 0 for i in range(r, m))


def verify_section_4_no_kedge():
    # 1. Explicit 4-point integer witness:
    # Convex adjacent (a1, a2, b1, b2) -> cr = 1, sig = (0, 0, 1, 1)
    cr_conv, sig_conv = k22_edge_signature((0, 0), (3, 0), (3, 3), (0, 3))
    # Non-convex a1=(1,1) strictly inside triangle a2=(0,0), b1=(5,0), b2=(0,5) -> cr = 0, sig = (0, 0, 1, 1)
    cr_nonc, sig_nonc = k22_edge_signature((1, 1), (0, 0), (5, 0), (0, 5))
    require(cr_conv == 1 and cr_nonc == 0, f"Unexpected witness cr: {(cr_conv, cr_nonc)}")
    require(sig_conv == (0, 0, 1, 1) and sig_nonc == (0, 0, 1, 1), f"Signature mismatch: {(sig_conv, sig_nonc)}")

    # 2. Deterministic LCG exact Fraction check on 50 straight-line drawings of K_{2,2,3} and K_{3,3,3}
    state = [1234567]

    def lcg():
        state[0] = (state[0] * 1103515245 + 12345) & 0x7FFFFFFF
        return (state[0] % 20001) - 10000

    for dims in [(2, 2, 3), (3, 3, 3)]:
        colors = [0] * dims[0] + [1] * dims[1] + [2] * dims[2]
        N = len(colors)
        edges = [(i, j) for i in range(N) for j in range(i + 1, N) if colors[i] != colors[j]]
        X_rows = []
        y_22, y_211, y_tot = [], [], []
        while len(X_rows) < 45:
            pts = [(lcg(), lcg()) for _ in range(N)]
            if any(orient2(pts[i], pts[j], pts[k]) == 0 for i, j, k in combinations(range(N), 3)):
                continue
            c22 = c211 = 0
            for a in range(len(edges)):
                u, v = edges[a]
                for b in range(a + 1, len(edges)):
                    x, y = edges[b]
                    if u == x or u == y or v == x or v == y:
                        continue
                    if seg_cross2(pts[u], pts[v], pts[x], pts[y]):
                        if len({colors[u], colors[v], colors[x], colors[y]}) == 2:
                            c22 += 1
                        else:
                            c211 += 1
            feats = [1]
            for c1, c2 in [(0, 1), (0, 2), (1, 2)]:
                c3 = 3 - c1 - c2
                s11 = s22 = s33 = s12 = s13 = s23 = 0
                for u, v in edges:
                    if (colors[u], colors[v]) == (c1, c2):
                        a_v, b_v = u, v
                    elif (colors[u], colors[v]) == (c2, c1):
                        a_v, b_v = v, u
                    else:
                        continue
                    L = [0, 0, 0]
                    R = [0, 0, 0]
                    for w in range(N):
                        if w == a_v or w == b_v:
                            continue
                        if orient2(pts[a_v], pts[b_v], pts[w]) > 0:
                            L[colors[w]] += 1
                        else:
                            R[colors[w]] += 1
                    s11 += L[c1] * R[c1]
                    s22 += L[c2] * R[c2]
                    s33 += L[c3] * R[c3]
                    s12 += L[c1] * L[c2] + R[c1] * R[c2]
                    s13 += L[c1] * L[c3] + R[c1] * R[c3]
                    s23 += L[c2] * L[c3] + R[c2] * R[c3]
                feats.extend([s11, s22, s33, s12, s13, s23])
            X_rows.append(feats)
            y_22.append(c22)
            y_211.append(c211)
            y_tot.append(c22 + c211)
        require(not exact_linear_system_consistent(X_rows, y_22), f"Unexpected cr_22 identity on K_{dims}")
        require(not exact_linear_system_consistent(X_rows, y_211), f"Unexpected cr_211 identity on K_{dims}")
        require(not exact_linear_system_consistent(X_rows, y_tot), f"Unexpected cr_tot identity on K_{dims}")
    print(
        "[PASS] Section 4: Tripartite quadratic k-edge non-existence verified "
        "(K_{2,2} missing-diagonal witness: cr=1 vs cr=0 share identical 4-edge sig (0,0,1,1); "
        "exact Fraction linear systems over 19 quadratic edge-color features inconsistent for "
        "cr_22, cr_211, cr_tot on K_{2,2,3} & K_{3,3,3})."
    )


# ---------------------------------------------------------------------------
# Section 5: Explicit Deterministic 2-Page Harborth Witnesses (8 Finite Sizes)
# ---------------------------------------------------------------------------
def cyclic_color_blocks(seq):
    """Count cyclic maximal monochromatic runs around the spine circle."""
    n = len(seq)
    return sum(1 for i in range(n) if seq[i] != seq[(i + 1) % n])


def verify_section_5_2page_attainment():
    witnesses = [
        ((2, 2, 2), 0, 6, (0, 1, 0, 2, 1, 2), 0x827),
        ((2, 2, 3), 2, 6, (0, 1, 0, 2, 1, 2, 2), 0x804F),
        ((2, 3, 3), 7, 6, (0, 1, 0, 2, 1, 1, 2, 2), 0x1100DF),
        ((3, 3, 3), 15, 6, (0, 1, 0, 0, 2, 1, 1, 2, 2), 0x7EE660),
        ((4, 4, 4), 60, 8, (0, 1, 1, 0, 2, 2, 0, 1, 1, 0, 2, 2), 0xBFC010070F3D),
        ((4, 4, 5), 92, 10, (0, 1, 2, 1, 0, 2, 2, 0, 1, 1, 0, 2, 2), 0x882FFF3865C500),
        ((6, 6, 6), 432, 8, (0, 1, 1, 1, 0, 0, 2, 2, 2, 0, 0, 1, 1, 1, 0, 2, 2, 2), 0xE20000FF7FFFE7F1E07C0F81807),
        (
            (8, 8, 8),
            1584,
            8,
            (0, 0, 1, 1, 1, 1, 0, 0, 2, 2, 2, 2, 0, 0, 1, 1, 1, 1, 0, 0, 2, 2, 2, 2),
            0x400000F0FFEFEFEFEFFEFF0FC03F00FC03F00F00F700F,
        ),
    ]
    checked = []
    for dims, expected_H, expected_blocks, seq, p1_mask in witnesses:
        require(seq.count(0) == dims[0] and seq.count(1) == dims[1] and seq.count(2) == dims[2], f"Seq counts mismatch {dims}")
        require(harborth_H(*dims) == expected_H, f"H{dims} != {expected_H}")
        n_blocks = cyclic_color_blocks(seq)
        require(n_blocks == expected_blocks, f"Block count mismatch on {dims}: {n_blocks} != {expected_blocks}")
        N = len(seq)
        edges = [(i, j) for i in range(N) for j in range(i + 1, N) if seq[i] != seq[j]]
        E = len(edges)
        require((p1_mask >> E) == 0, f"p1_mask overflow on {dims}")
        cr = 0
        for a in range(E):
            i, j = edges[a]
            pa = (p1_mask >> a) & 1
            for b in range(a + 1, E):
                if ((p1_mask >> b) & 1) != pa:
                    continue
                k, l = edges[b]
                if i == k or i == l or j == k or j == l:
                    continue
                if (i < k < j < l) or (k < i < l < j):
                    cr += 1
        require(cr == expected_H, f"2-page K_{dims}: cr={cr} != H={expected_H}")
        checked.append(f"K_{{{dims[0]},{dims[1]},{dims[2]}}}={cr}[{n_blocks}blk]")
    print(f"[PASS] Section 5: Explicit deterministic 2-page Harborth attainment verified ({', '.join(checked)}).")


# ---------------------------------------------------------------------------
# Section 6: Exact 2-Edge Rerouting Slack on Octahedral Harborth K_{n,n,n}
# ---------------------------------------------------------------------------
def _dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _cross3(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def _det3(u, v, w):
    return _dot3(u, _cross3(v, w))


def _geodesic_cross(u1, v1, u2, v2):
    n1 = _cross3(u1, v1)
    n2 = _cross3(u2, v2)
    s1, s2 = _dot3(n1, u2), _dot3(n1, v2)
    t1, t2 = _dot3(n2, u1), _dot3(n2, v1)
    require(s1 != 0 and s2 != 0 and t1 != 0 and t2 != 0, "Degenerate octahedral triple")
    if (s1 > 0) == (s2 > 0) or (t1 > 0) == (t2 > 0):
        return False
    p = _cross3(n1, n2)
    neg_p = (-p[0], -p[1], -p[2])

    def on_minor(x, u, v, n):
        return _dot3(_cross3(u, x), n) > 0 and _dot3(_cross3(x, v), n) > 0

    return (on_minor(p, u1, v1, n1) and on_minor(p, u2, v2, n2)) or (
        on_minor(neg_p, u1, v1, n1) and on_minor(neg_p, u2, v2, n2)
    )


def _build_oct_harborth(n):
    h = n // 2
    poles = [
        (0, (1, 0, 0), (0, 2, 3)),
        (0, (-1, 0, 0), (0, 2, 3)),
        (1, (0, 1, 0), (3, 0, 2)),
        (1, (0, -1, 0), (3, 0, 2)),
        (2, (0, 0, 1), (2, 3, 0)),
        (2, (0, 0, -1), (2, 3, 0)),
    ]
    S_BIG, S_MICRO, S_BASE, S_CLONE = 10**12, 10**3, 10**18, 10**10
    pts, colors = [], []
    for pid, (col, b, t) in enumerate(poles):
        mj = (
            (pid * 17 + 11) * (1 if pid % 2 == 0 else -1),
            (pid * 29 + 23) * (1 if (pid // 2) % 2 == 0 else -1),
            (pid * 43 + 37) * (1 if (pid // 3) % 2 == 0 else -1),
        )
        bj = (S_BIG * b[0] + S_MICRO * mj[0], S_BIG * b[1] + S_MICRO * mj[1], S_BIG * b[2] + S_MICRO * mj[2])
        for m in range(h):
            sc = S_CLONE * (2 * m + 1 - h)
            bend = (m * m * 3 + pid + 1, m * m * 5 + 2, m * m * 7 + 3)
            pts.append((S_BASE * bj[0] + sc * t[0] + bend[0], S_BASE * bj[1] + sc * t[1] + bend[1], S_BASE * bj[2] + sc * t[2] + bend[2]))
            colors.append(col)
    return pts, colors


def verify_section_6_rerouting_slack():
    expected = {
        4: (60, Fraction(3, 4), 42, 48),
        6: (432, Fraction(11, 16), 84, 108),
        8: (1584, Fraction(29, 44), 138, 192),
    }
    summaries = []
    for n, (exp_H, exp_ratio, exp_tight, exp_E) in expected.items():
        pts, colors = _build_oct_harborth(n)
        N = len(pts)
        edges = [(i, j) for i in range(N) for j in range(i + 1, N) if colors[i] != colors[j]]
        E = len(edges)
        require(E == exp_E, f"Oct K_{n}: E={E} != {exp_E}")
        edge_id = {e: idx for idx, e in enumerate(edges)}
        cross_mask = [0] * E
        inc_mask = [0] * N
        for idx, (a, b) in enumerate(edges):
            inc_mask[a] |= (1 << idx)
            inc_mask[b] |= (1 << idx)
        cr_tot = 0
        for a in range(E):
            u, v = edges[a]
            for b in range(a + 1, E):
                x, y = edges[b]
                if u == x or u == y or v == x or v == y:
                    continue
                if _geodesic_cross(pts[u], pts[v], pts[x], pts[y]):
                    cross_mask[a] |= (1 << b)
                    cross_mask[b] |= (1 << a)
                    cr_tot += 1
        require(cr_tot == exp_H, f"Oct K_{n}: cr={cr_tot} != {exp_H}")

        rot = {}
        for w in range(N):
            nbrs = [u for u in range(N) if colors[u] != colors[w]]
            ref = pts[nbrs[0]]

            def cmp_v(u, v):
                hu = 0 if _det3(pts[w], ref, pts[u]) > 0 else 1
                hv = 0 if _det3(pts[w], ref, pts[v]) > 0 else 1
                if hu != hv:
                    return -1 if hu < hv else 1
                d = _det3(pts[w], pts[u], pts[v])
                require(d != 0, "Coplanar rays at w")
                return -1 if d > 0 else 1

            rot[w] = [nbrs[0]] + sorted(nbrs[1:], key=cmp_to_key(cmp_v))

        sum_chi = 0
        sum_slack = 0
        tight_edges = 0
        for idx, (u, v) in enumerate(edges):
            chi_uv = cross_mask[idx].bit_count()
            sum_chi += chi_uv
            best_s = None
            c3 = 3 - colors[u] - colors[v]
            for w in range(N):
                if colors[w] != c3:
                    continue
                e_uw = edge_id[(min(u, w), max(u, w))]
                e_wv = edge_id[(min(w, v), max(w, v))]
                sym_disj = ((cross_mask[e_uw] ^ cross_mask[e_wv]) & ~(inc_mask[u] | inc_mask[v])).bit_count()
                rw = rot[w]
                pu, pv = rw.index(u), rw.index(v)
                deg_w = len(rw)
                rho = min((pv - pu - 1) % deg_w, (pu - pv - 1) % deg_w)
                slack = sym_disj + rho - chi_uv
                require(slack >= 0, f"Negative rerouting slack at n={n}")
                sum_slack += slack
                if best_s is None or slack < best_s:
                    best_s = slack
            if best_s == 0:
                tight_edges += 1
        # Exact ratio: (avg slack over all E*n triples) / (avg chi over all E edges) = sum_slack / (n * sum_chi)
        ratio = Fraction(sum_slack, n * sum_chi)
        require(ratio == exp_ratio, f"Rerouting slack ratio n={n}: {ratio} != {exp_ratio}")
        require(tight_edges == exp_tight, f"Rerouting tight edges n={n}: {tight_edges} != {exp_tight}")
        summaries.append(f"K_{{{n},{n},{n}}}:avg_slack/chi={ratio},tight={tight_edges}/{E}")
    print(f"[PASS] Section 6: Exact 2-edge rerouting slack on octahedral Harborth verified ({'; '.join(summaries)}).")


# ---------------------------------------------------------------------------
# Section 7: Exact Parity-Preserving 1- & 2-Vertex Deletion + Coarsening LP
# ---------------------------------------------------------------------------
def harborth_multi(xs):
    r = len(xs)
    s = sum(xs)
    c = sum(1 for x in xs if x % 2 == 1)
    sum4 = sum(a * b * d * e for a, b, d, e in combinations(xs, 4))
    c2 = c // 2
    t_c = 3 * (c2 * (c2 - 1) // 2)
    sum_ee = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if xs[i] % 2 == 0 and xs[j] % 2 == 0)
    sum_eo = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if (xs[i] + xs[j]) % 2 == 1)
    sum_oo = sum(xs[i] * xs[j] for i in range(r) for j in range(i + 1, r) if xs[i] % 2 == 1 and xs[j] % 2 == 1)
    bracket = 3 * sum4 + t_c - (c // 2) * sum_ee - ((c - 1) // 2) * sum_eo - ((c - 2) // 2) * sum_oo
    require(bracket % 8 == 0, f"Harborth bracket mod 8 != 0 on {xs}")
    pair_term = sum(z(x) * z(s - x) for x in xs) - sum(z(xs[i]) * z(xs[j]) for i in range(r) for j in range(i + 1, r))
    return bracket // 8 + pair_term


def solve_lp_max_exact_bland(c_vec, A_le, b_le):
    """Exact Fraction simplex with Bland's anti-cycling rule: max c^T x s.t. A x <= b, x >= 0 (b >= 0)."""
    m = len(A_le)
    n = len(c_vec)
    tab = []
    for i in range(m):
        tab.append([Fraction(v) for v in A_le[i]] + [Fraction(1 if i == j else 0) for j in range(m)] + [Fraction(b_le[i])])
    tab.append([-Fraction(v) for v in c_vec] + [Fraction(0)] * (m + 1))
    basis = [n + i for i in range(m)]
    ncols = n + m
    while True:
        piv_c = None
        for j in range(ncols):
            if tab[m][j] < 0:
                piv_c = j
                break
        if piv_c is None:
            break
        piv_r = None
        best_ratio = None
        for i in range(m):
            if tab[i][piv_c] > 0:
                ratio = exact_frac_div(tab[i][ncols], tab[i][piv_c])
                if best_ratio is None or ratio < best_ratio or (ratio == best_ratio and basis[i] < basis[piv_r]):
                    best_ratio = ratio
                    piv_r = i
        require(piv_r is not None, "Unbounded deletion LP")
        pv = tab[piv_r][piv_c]
        tab[piv_r] = [exact_frac_div(v, pv) for v in tab[piv_r]]
        for i in range(m + 1):
            if i != piv_r and tab[i][piv_c] != 0:
                fac = tab[i][piv_c]
                tab[i] = [tab[i][j] - fac * tab[piv_r][j] for j in range(ncols + 1)]
        basis[piv_r] = piv_c
    return tab[m][ncols]


def verify_section_7_deletion_coarsening_lp():
    cases = [
        ((4, 4, 4), 60, Fraction(60, 1)),
        ((4, 4, 5), 92, Fraction(89, 1)),
        ((4, 4, 7), 168, Fraction(7080, 43)),
        ((4, 5, 5), 136, Fraction(644, 5)),
        ((5, 5, 5), 192, Fraction(2040, 11)),
        ((3, 4, 5), 62, Fraction(229, 4)),
        ((2, 2, 2, 2), 6, Fraction(6, 1)),
        ((3, 3, 3, 3), 82, Fraction(153, 2)),
        ((4, 4, 4, 4), 312, Fraction(312, 1)),
    ]
    out = []
    for xs, exp_H, exp_opt in cases:
        r = len(xs)
        s = sum(xs)
        require(harborth_multi(xs) == exp_H, f"H{xs} != {exp_H}")
        # Crossing types: (kind, mult_dict, matching_or_None)
        # For r = 4, separate the 3 distinct 4-color matchings (total 6 + 12 + 3 = 21 types)!
        types = []
        for i, j in combinations(range(r), 2):
            if xs[i] >= 2 and xs[j] >= 2:
                types.append(("22", {i: 2, j: 2}, ((i, j), (i, j))))
        for i in range(r):
            if xs[i] >= 2:
                for j, k in combinations([t for t in range(r) if t != i], 2):
                    types.append(("211", {i: 2, j: 1, k: 1}, ((i, j), (i, k))))
        for a, b, c, d in combinations(range(r), 4):
            for m_pair in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
                types.append(("1111", {a: 1, b: 1, c: 1, d: 1}, m_pair))
        if r == 4:
            require(len(types) == 21, f"Expected 21 matching-resolved types for r=4, got {len(types)}")

        ops = []
        for i in range(r):
            if xs[i] >= 2:
                x2 = list(xs); x2[i] -= 1
                ops.append((harborth_multi(tuple(x2)), [Fraction(xs[i] - md.get(i, 0), xs[i]) for _, md, _ in types]))
            if xs[i] >= 3:
                x2 = list(xs); x2[i] -= 2
                den = xs[i] * (xs[i] - 1) // 2
                ops.append((harborth_multi(tuple(x2)), [Fraction((xs[i] - md.get(i, 0)) * (xs[i] - md.get(i, 0) - 1) // 2, den) for _, md, _ in types]))
        for i, j in combinations(range(r), 2):
            if xs[i] >= 2 and xs[j] >= 2:
                x2 = list(xs); x2[i] -= 1; x2[j] -= 1
                ops.append((harborth_multi(tuple(x2)), [Fraction((xs[i] - md.get(i, 0)) * (xs[j] - md.get(j, 0)), xs[i] * xs[j]) for _, md, _ in types]))
            ops.append((z(xs[i]) * z(xs[j]), [Fraction(1 if (kind == "22" and md.get(i, 0) == 2 and md.get(j, 0) == 2) else 0) for kind, md, _ in types]))
        for i in range(r):
            ops.append((z(xs[i]) * z(s - xs[i]), [Fraction(1 if md.get(i, 0) == 2 else 0) for _, md, _ in types]))
        if r == 4:
            for mask in range(1, (1 << (r - 1)) - 1):
                p0 = set([0] + [i for i in range(1, r) if (mask >> (i - 1)) & 1 == 0])
                p1 = set(i for i in range(1, r) if (mask >> (i - 1)) & 1 == 1)
                if len(p0) <= 1 or len(p1) <= 1:
                    continue
                rhs = z(sum(xs[i] for i in p0)) * z(sum(xs[i] for i in p1))
                # Exact survival of matching ((u1,v1),(u2,v2)): BOTH edges must cross (p0 | p1)!
                vec = [
                    Fraction(1 if (((e1[0] in p0) != (e1[1] in p0)) and ((e2[0] in p0) != (e2[1] in p0))) else 0)
                    for _, _, (e1, e2) in types
                ]
                ops.append((rhs, vec))
            for i, j in combinations(range(4), 2):
                rem = [k for k in range(4) if k not in (i, j)]
                rhs = harborth_H(xs[i] + xs[j], xs[rem[0]], xs[rem[1]])
                ij = {i, j}
                # Exact survival under merging i+j: NEITHER edge may connect i and j!
                vec = [
                    Fraction(1 if ({e1[0], e1[1]} != ij and {e2[0], e2[1]} != ij) else 0)
                    for _, _, (e1, e2) in types
                ]
                ops.append((rhs, vec))

        opt = solve_lp_max_exact_bland([op[0] for op in ops], [[op[1][ti] for op in ops] for ti in range(len(types))], [Fraction(1)] * len(types))
        require(opt == exp_opt, f"Deletion LP K_{xs}: got {opt} != {exp_opt}")
        out.append(f"K_{xs}:{opt}/{exp_H}")
    print(f"[PASS] Section 7: Exact 1/2-vertex deletion + bipartite + 2/3-part coarsening LP barrier verified ({', '.join(out)}).")


def main():
    verify_section_1_scalar_and_decoupled()
    verify_section_2_k447_phantom()
    verify_section_3_k455()
    verify_section_4_no_kedge()
    verify_section_5_2page_attainment()
    verify_section_6_rerouting_slack()
    verify_section_7_deletion_coarsening_lp()
    print("\nALL 7 CLASSIC & FINITE BARRIER SECTIONS PASSED 100% (PURE PYTHON STDLIB, ZERO FLOATS, ZERO ASSERTS).")


if __name__ == "__main__":
    main()
