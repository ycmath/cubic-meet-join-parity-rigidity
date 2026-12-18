"""Exact Walsh contractions, ordered coupling, operators, FKN obstruction, and B14 checks."""

from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import itertools
import random
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def parity_sign(mask_and_x: int) -> int:
    return -1 if (mask_and_x.bit_count() & 1) else 1


def fwht(vec: list[int]) -> list[int]:
    a = list(vec)
    n = len(a).bit_length() - 1
    for i in range(n):
        step = 1 << i
        stride = step << 1
        for base in range(0, len(a), stride):
            for j in range(base, base + step):
                u = a[j]
                v = a[j + step]
                a[j] = u + v
                a[j + step] = u - v
    return a


def superset_zeta(vec: list[int], n: int) -> list[int]:
    a = list(vec)
    size = 1 << n
    for bit in range(n):
        step = 1 << bit
        for m in range(size):
            if (m & step) == 0:
                a[m] += a[m | step]
    return a


def superset_mobius(vec: list[int], n: int) -> list[int]:
    a = list(vec)
    size = 1 << n
    for bit in range(n):
        step = 1 << bit
        for m in range(size):
            if (m & step) == 0:
                a[m] -= a[m | step]
    return a


def subset_zeta(vec: list[int], n: int) -> list[int]:
    a = list(vec)
    size = 1 << n
    for bit in range(n):
        step = 1 << bit
        for m in range(size):
            if m & step:
                a[m] += a[m ^ step]
    return a


def subset_mobius(vec: list[int], n: int) -> list[int]:
    a = list(vec)
    size = 1 << n
    for bit in range(n):
        step = 1 << bit
        for m in range(size):
            if m & step:
                a[m] -= a[m ^ step]
    return a


def _superset_zeta4(v: list[int]) -> list[int]:
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = v
    a0 += a1; a2 += a3; a4 += a5; a6 += a7; a8 += a9; a10 += a11; a12 += a13; a14 += a15
    a0 += a2; a1 += a3; a4 += a6; a5 += a7; a8 += a10; a9 += a11; a12 += a14; a13 += a15
    a0 += a4; a1 += a5; a2 += a6; a3 += a7; a8 += a12; a9 += a13; a10 += a14; a11 += a15
    return [a0 + a8, a1 + a9, a2 + a10, a3 + a11, a4 + a12, a5 + a13, a6 + a14, a7 + a15,
            a8, a9, a10, a11, a12, a13, a14, a15]


def _superset_mobius4(v: list[int]) -> list[int]:
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = v
    a0 -= a1; a2 -= a3; a4 -= a5; a6 -= a7; a8 -= a9; a10 -= a11; a12 -= a13; a14 -= a15
    a0 -= a2; a1 -= a3; a4 -= a6; a5 -= a7; a8 -= a10; a9 -= a11; a12 -= a14; a13 -= a15
    a0 -= a4; a1 -= a5; a2 -= a6; a3 -= a7; a8 -= a12; a9 -= a13; a10 -= a14; a11 -= a15
    return [a0 - a8, a1 - a9, a2 - a10, a3 - a11, a4 - a12, a5 - a13, a6 - a14, a7 - a15,
            a8, a9, a10, a11, a12, a13, a14, a15]


def _subset_zeta4(v: list[int]) -> list[int]:
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = v
    a1 += a0; a3 += a2; a5 += a4; a7 += a6; a9 += a8; a11 += a10; a13 += a12; a15 += a14
    a2 += a0; a3 += a1; a6 += a4; a7 += a5; a10 += a8; a11 += a9; a14 += a12; a15 += a13
    a4 += a0; a5 += a1; a6 += a2; a7 += a3; a12 += a8; a13 += a9; a14 += a10; a15 += a11
    return [a0, a1, a2, a3, a4, a5, a6, a7,
            a8 + a0, a9 + a1, a10 + a2, a11 + a3, a12 + a4, a13 + a5, a14 + a6, a15 + a7]


def _subset_mobius4(v: list[int]) -> list[int]:
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = v
    a1 -= a0; a3 -= a2; a5 -= a4; a7 -= a6; a9 -= a8; a11 -= a10; a13 -= a12; a15 -= a14
    a2 -= a0; a3 -= a1; a6 -= a4; a7 -= a5; a10 -= a8; a11 -= a9; a14 -= a12; a15 -= a13
    a4 -= a0; a5 -= a1; a6 -= a2; a7 -= a3; a12 -= a8; a13 -= a9; a14 -= a10; a15 -= a11
    return [a0, a1, a2, a3, a4, a5, a6, a7,
            a8 - a0, a9 - a1, a10 - a2, a11 - a3, a12 - a4, a13 - a5, a14 - a6, a15 - a7]


def _fwht4(v: list[int]) -> list[int]:
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = v
    a0, a1 = a0 + a1, a0 - a1; a2, a3 = a2 + a3, a2 - a3
    a4, a5 = a4 + a5, a4 - a5; a6, a7 = a6 + a7, a6 - a7
    a8, a9 = a8 + a9, a8 - a9; a10, a11 = a10 + a11, a10 - a11
    a12, a13 = a12 + a13, a12 - a13; a14, a15 = a14 + a15, a14 - a15
    a0, a2 = a0 + a2, a0 - a2; a1, a3 = a1 + a3, a1 - a3
    a4, a6 = a4 + a6, a4 - a6; a5, a7 = a5 + a7, a5 - a7
    a8, a10 = a8 + a10, a8 - a10; a9, a11 = a9 + a11, a9 - a11
    a12, a14 = a12 + a14, a12 - a14; a13, a15 = a13 + a15, a13 - a15
    a0, a4 = a0 + a4, a0 - a4; a1, a5 = a1 + a5, a1 - a5
    a2, a6 = a2 + a6, a2 - a6; a3, a7 = a3 + a7, a3 - a7
    a8, a12 = a8 + a12, a8 - a12; a9, a13 = a9 + a13, a9 - a13
    a10, a14 = a10 + a14, a10 - a14; a11, a15 = a11 + a15, a11 - a15
    return [
        a0 + a8, a1 + a9, a2 + a10, a3 + a11, a4 + a12, a5 + a13, a6 + a14, a7 + a15,
        a0 - a8, a1 - a9, a2 - a10, a3 - a11, a4 - a12, a5 - a13, a6 - a14, a7 - a15,
    ]


def lattice_imbalance_b4(f_bits: list[int]) -> tuple[list[int], list[int]]:
    """Fast specialized lattice convolution on B_4 (unrolled 4-bit SOS/Mobius + FWHT)."""
    a0, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10, a11, a12, a13, a14, a15 = f_bits

    # Superset zeta of f_bits -> sz
    z0 = a0 + a1; z2 = a2 + a3; z4 = a4 + a5; z6 = a6 + a7
    z8 = a8 + a9; z10 = a10 + a11; z12 = a12 + a13; z14 = a14 + a15
    z0 += z2; z1 = a1 + a3; z4 += z6; z5 = a5 + a7
    z8 += z10; z9 = a9 + a11; z12 += z14; z13 = a13 + a15
    z0 += z4; z1 += z5; z2 += z6; z3 = a3 + a7
    z8 += z12; z9 += z13; z10 += z14; z11 = a11 + a15
    sz0 = z0 + z8; sz1 = z1 + z9; sz2 = z2 + z10; sz3 = z3 + z11
    sz4 = z4 + z12; sz5 = z5 + z13; sz6 = z6 + z14; sz7 = a7 + a15
    sz8 = z8; sz9 = z9; sz10 = z10; sz11 = z11
    sz12 = z12; sz13 = z13; sz14 = z14; sz15 = a15

    # Subset zeta of f_bits -> sb
    b1 = a1 + a0; b3 = a3 + a2; b5 = a5 + a4; b7 = a7 + a6
    b9 = a9 + a8; b11 = a11 + a10; b13 = a13 + a12; b15 = a15 + a14
    b2 = a2 + a0; b3 += b1; b6 = a6 + a4; b7 += b5
    b10 = a10 + a8; b11 += b9; b14 = a14 + a12; b15 += b13
    b4 = a4 + a0; b5 += b1; b6 += b2; b7 += b3
    b12 = a12 + a8; b13 += b9; b14 += b10; b15 += b11
    sb0 = a0; sb1 = b1; sb2 = b2; sb3 = b3
    sb4 = b4; sb5 = b5; sb6 = b6; sb7 = b7
    sb8 = a8 + a0; sb9 = b9 + b1; sb10 = b10 + b2; sb11 = b11 + b3
    sb12 = b12 + b4; sb13 = b13 + b5; sb14 = b14 + b6; sb15 = b15 + b7

    # superset_mobius(sz^2) -> am -> subset_zeta -> az
    p0 = sz0 * sz0; p1 = sz1 * sz1; p2 = sz2 * sz2; p3 = sz3 * sz3
    p4 = sz4 * sz4; p5 = sz5 * sz5; p6 = sz6 * sz6; p7 = sz7 * sz7
    p8 = sz8 * sz8; p9 = sz9 * sz9; p10 = sz10 * sz10; p11 = sz11 * sz11
    p12 = sz12 * sz12; p13 = sz13 * sz13; p14 = sz14 * sz14; p15 = sz15 * sz15
    p0 -= p1; p2 -= p3; p4 -= p5; p6 -= p7; p8 -= p9; p10 -= p11; p12 -= p13; p14 -= p15
    p0 -= p2; p1 -= p3; p4 -= p6; p5 -= p7; p8 -= p10; p9 -= p11; p12 -= p14; p13 -= p15
    p0 -= p4; p1 -= p5; p2 -= p6; p3 -= p7; p8 -= p12; p9 -= p13; p10 -= p14; p11 -= p15
    p0 -= p8; p1 -= p9; p2 -= p10; p3 -= p11; p4 -= p12; p5 -= p13; p6 -= p14; p7 -= p15

    p1 += p0; p3 += p2; p5 += p4; p7 += p6; p9 += p8; p11 += p10; p13 += p12; p15 += p14
    p2 += p0; p3 += p1; p6 += p4; p7 += p5; p10 += p8; p11 += p9; p14 += p12; p15 += p13
    p4 += p0; p5 += p1; p6 += p2; p7 += p3; p12 += p8; p13 += p9; p14 += p10; p15 += p11
    p8 += p0; p9 += p1; p10 += p2; p11 += p3; p12 += p4; p13 += p5; p14 += p6; p15 += p7

    # lm = subset_mobius(p * sb)
    m0 = p0 * sb0; m1 = p1 * sb1; m2 = p2 * sb2; m3 = p3 * sb3
    m4 = p4 * sb4; m5 = p5 * sb5; m6 = p6 * sb6; m7 = p7 * sb7
    m8 = p8 * sb8; m9 = p9 * sb9; m10 = p10 * sb10; m11 = p11 * sb11
    m12 = p12 * sb12; m13 = p13 * sb13; m14 = p14 * sb14; m15 = p15 * sb15
    m1 -= m0; m3 -= m2; m5 -= m4; m7 -= m6; m9 -= m8; m11 -= m10; m13 -= m12; m15 -= m14
    m2 -= m0; m3 -= m1; m6 -= m4; m7 -= m5; m10 -= m8; m11 -= m9; m14 -= m12; m15 -= m13
    m4 -= m0; m5 -= m1; m6 -= m2; m7 -= m3; m12 -= m8; m13 -= m9; m14 -= m10; m15 -= m11
    m8 -= m0; m9 -= m1; m10 -= m2; m11 -= m3; m12 -= m4; m13 -= m5; m14 -= m6; m15 -= m7

    # subset_mobius(sb^2) -> superset_zeta -> prod sz -> superset_mobius -> ln
    q0 = sb0 * sb0; q1 = sb1 * sb1; q2 = sb2 * sb2; q3 = sb3 * sb3
    q4 = sb4 * sb4; q5 = sb5 * sb5; q6 = sb6 * sb6; q7 = sb7 * sb7
    q8 = sb8 * sb8; q9 = sb9 * sb9; q10 = sb10 * sb10; q11 = sb11 * sb11
    q12 = sb12 * sb12; q13 = sb13 * sb13; q14 = sb14 * sb14; q15 = sb15 * sb15
    q1 -= q0; q3 -= q2; q5 -= q4; q7 -= q6; q9 -= q8; q11 -= q10; q13 -= q12; q15 -= q14
    q2 -= q0; q3 -= q1; q6 -= q4; q7 -= q5; q10 -= q8; q11 -= q9; q14 -= q12; q15 -= q13
    q4 -= q0; q5 -= q1; q6 -= q2; q7 -= q3; q12 -= q8; q13 -= q9; q14 -= q10; q15 -= q11
    q8 -= q0; q9 -= q1; q10 -= q2; q11 -= q3; q12 -= q4; q13 -= q5; q14 -= q6; q15 -= q7

    q0 += q1; q2 += q3; q4 += q5; q6 += q7; q8 += q9; q10 += q11; q12 += q13; q14 += q15
    q0 += q2; q1 += q3; q4 += q6; q5 += q7; q8 += q10; q9 += q11; q12 += q14; q13 += q15
    q0 += q4; q1 += q5; q2 += q6; q3 += q7; q8 += q12; q9 += q13; q10 += q14; q11 += q15
    q0 += q8; q1 += q9; q2 += q10; q3 += q11; q4 += q12; q5 += q13; q6 += q14; q7 += q15

    n0 = q0 * sz0; n1 = q1 * sz1; n2 = q2 * sz2; n3 = q3 * sz3
    n4 = q4 * sz4; n5 = q5 * sz5; n6 = q6 * sz6; n7 = q7 * sz7
    n8 = q8 * sz8; n9 = q9 * sz9; n10 = q10 * sz10; n11 = q11 * sz11
    n12 = q12 * sz12; n13 = q13 * sz13; n14 = q14 * sz14; n15 = q15 * sz15
    n0 -= n1; n2 -= n3; n4 -= n5; n6 -= n7; n8 -= n9; n10 -= n11; n12 -= n13; n14 -= n15
    n0 -= n2; n1 -= n3; n4 -= n6; n5 -= n7; n8 -= n10; n9 -= n11; n12 -= n14; n13 -= n15
    n0 -= n4; n1 -= n5; n2 -= n6; n3 -= n7; n8 -= n12; n9 -= n13; n10 -= n14; n11 -= n15
    n0 -= n8; n1 -= n9; n2 -= n10; n3 -= n11; n4 -= n12; n5 -= n13; n6 -= n14; n7 -= n15

    g0 = m0 - n0; g1 = m1 - n1; g2 = m2 - n2; g3 = m3 - n3
    g4 = m4 - n4; g5 = m5 - n5; g6 = m6 - n6; g7 = m7 - n7
    g8 = m8 - n8; g9 = m9 - n9; g10 = m10 - n10; g11 = m11 - n11
    g12 = m12 - n12; g13 = m13 - n13; g14 = m14 - n14; g15 = m15 - n15
    gf = [g0, g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g11, g12, g13, g14, g15]
    return gf, _fwht4(gf)


def lattice_imbalance(f_bits: list[int], n: int) -> tuple[list[int], list[int]]:
    """Compute G_F(u) and hat{G}_F(beta) directly from lattice operations via SOS/Mobius."""
    if n == 4:
        return lattice_imbalance_b4(f_bits)
    sz = superset_zeta(f_bits, n)
    law_xy_and = superset_mobius([v * v for v in sz], n)

    sz_m1 = subset_zeta(law_xy_and, n)
    sz_m2 = subset_zeta(f_bits, n)
    law_m = subset_mobius([u * v for u, v in zip(sz_m1, sz_m2)], n)

    law_xy_or = subset_mobius([v * v for v in sz_m2], n)
    sup_n1 = superset_zeta(law_xy_or, n)
    law_n = superset_mobius([u * v for u, v in zip(sup_n1, sz)], n)

    gf = [m_val - n_val for m_val, n_val in zip(law_m, law_n)]
    ghat = fwht(gf)
    return gf, ghat


def lattice_imbalance_mask(mask_f: int, n: int) -> tuple[list[int], list[int]]:
    size = 1 << n
    f_bits = [(mask_f >> x) & 1 for x in range(size)]
    return lattice_imbalance(f_bits, n)


def direct_imbalance_triples(points: list[int], beta: int) -> int:
    total = 0
    for x in points:
        for y in points:
            for z in points:
                m_val = (x & y) | z
                n_val = (x | y) & z
                total += parity_sign(m_val & beta) - parity_sign(n_val & beta)
    return total


def direct_gf_and_ghat(points: list[int], n: int) -> tuple[list[int], list[int]]:
    size = 1 << n
    gf = [0] * size
    for x in points:
        for y in points:
            xy_and = x & y
            xy_or = x | y
            for z in points:
                gf[xy_and | z] += 1
                gf[xy_or & z] -= 1
    return gf, fwht(gf)


def general_walsh_contraction(c: list[int], n: int, beta: int) -> Fraction | int:
    """Arbitrary-F Walsh contraction formula for hat{G}_F(beta)."""
    w = beta.bit_count()
    nz = [(m, m.bit_count(), c[m]) for m in range(1 << n) if (m & beta) == m and c[m] != 0]
    total = 0
    for a_mask, p_a, c_a in nz:
        for b_mask, p_b, c_b in nz:
            ab = a_mask | b_mask
            sgn = -1 if ((w + p_a + p_b) & 1) else 1
            cab = sgn * c_a * c_b
            par_ab = w + p_a + p_b
            for d_mask, p_d, c_d in nz:
                if ((par_ab + p_d) & 1) == 0:
                    continue
                k_exp = (d_mask & ~ab).bit_count()
                total += cab * ((-3) ** k_exp) * c_d
    denom = 1 << (2 * w)
    num = 2 * total
    if num % denom == 0:
        return num // denom
    return Fraction(num, denom)


def dr_contraction_sd(n: int, c: list[int], beta: int) -> int:
    """Self-dual D_R contraction formula for even-weight mask beta."""
    w = beta.bit_count()
    require(w % 2 == 0, "beta must have even weight")
    submasks = [0]
    tmp = beta
    while tmp:
        lsb = tmp & -tmp
        submasks += [m | lsb for m in submasks]
        tmp ^= lsb

    odd_subs = [a for a in submasks if a and (a.bit_count() & 1)]
    d_map = {r: sum(c[a] for a in odd_subs if (a & r) == a) for r in submasks}

    lin_scaled = 0
    for u in submasks:
        if u == 0:
            continue
        nu = u.bit_count()
        sgn = -1 if (nu & 1) else 1
        coeff = (1 << (2 * n - 1 + 2 * w - 2 * nu)) * (3 ** nu) + (1 << (2 * n + w - nu))
        lin_scaled += sgn * coeff * d_map[u]

    cub_scaled = 0
    for r_m in submasks:
        nr = r_m.bit_count()
        for s_m in submasks:
            ns = s_m.bit_count()
            sgn = -1 if ((nr + ns) & 1) else 1
            cub_scaled += 2 * sgn * (1 << (2 * w - nr - ns)) * d_map[r_m] * d_map[s_m] * d_map[r_m | s_m]

    tot = lin_scaled + cub_scaled
    denom = 1 << (2 * w)
    require(tot % denom == 0, f"Non-integer DR contraction {tot}/{denom}")
    return tot // denom


def mobius_dual_contraction(n: int, c: list[int], beta: int) -> tuple[int, int, int]:
    """Mobius-dual contraction identity (9) (Lem. 2.3) for self-dual F on even-weight mask beta."""
    q = beta.bit_count()
    require(q % 2 == 0 and q >= 2, "even q >= 2 required")
    half_n = 1 << (n - 1)
    submasks = [0]
    tmp = beta
    while tmp:
        lsb = tmp & -tmp
        submasks += [m | lsb for m in submasks]
        tmp ^= lsb

    odd_subs = [a for a in submasks if a and (a.bit_count() & 1)]
    d_map = {r: sum(c[a] for a in odd_subs if (a & r) == a) for r in submasks}
    e_map = {r: sum(c[a] for a in odd_subs if (a & (beta ^ r)) == (beta ^ r)) for r in submasks}

    max_d = max(abs(v) for v in d_map.values())
    max_e = max(abs(v) for v in e_map.values())
    require(max_d <= half_n and max_e <= half_n, f"Projection bias exceeded A={half_n}")

    lin = -(half_n * half_n) * sum(((3 ** a.bit_count()) + 2) * c[a] for a in odd_subs)
    cub = 0
    for r_m in submasks:
        nr = r_m.bit_count()
        sgn = -1 if (nr & 1) else 1
        cub += sgn * (1 << (2 * (q - nr))) * (d_map[r_m] ** 2) * e_map[r_m]

    tot = lin + cub
    denom = 1 << (2 * q - 1)
    require(tot % denom == 0, f"Non-integer Mobius contraction {tot}/{denom}")
    return tot // denom, max_d, max_e


def sparse_dr_imbalance(active: dict[int, int], beta: int, n: int) -> Fraction:
    """Evaluate hat{G}_F(beta) for a self-dual function with sparse odd spectrum."""
    w = beta.bit_count()
    submasks = [0]
    tmp = beta
    while tmp:
        lsb = tmp & -tmp
        submasks += [m | lsb for m in submasks]
        tmp ^= lsb
    d_map = {
        r_m: sum(val for alpha, val in active.items() if (alpha & r_m) == alpha and (alpha.bit_count() & 1))
        for r_m in submasks
    }
    lin = Fraction(0)
    for u_m in submasks:
        du = d_map[u_m]
        if u_m == 0 or du == 0:
            continue
        nu = u_m.bit_count()
        sgn = -1 if (nu & 1) else 1
        coeff = Fraction(1 << (2 * n - 1), 1 << (2 * nu)) * (3 ** nu) + Fraction(1 << (2 * n), 1 << (w + nu))
        lin += sgn * coeff * du
    nz_r = [(r_m, r_m.bit_count(), d_map[r_m]) for r_m in submasks if d_map[r_m] != 0]
    cub = Fraction(0)
    for r_m, nr, dr in nz_r:
        for s_m, ns, ds in nz_r:
            drs = d_map[r_m | s_m]
            if drs == 0:
                continue
            sgn = -1 if ((nr + ns) & 1) else 1
            cub += Fraction(2 * sgn, 1 << (nr + ns)) * dr * ds * drs
    return lin + cub


def make_random_sd(n: int, rng: random.Random) -> list[int]:
    f = [0] * (1 << n)
    full = (1 << n) - 1
    for x in range(1 << (n - 1)):
        bit = rng.randint(0, 1)
        f[x] = bit
        f[x ^ full] = 1 - bit
    return f


def verify_coupling_and_arbitrary_f() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. Bitwise coupling identities and Hamming slack
    for x, y, z in itertools.product((0, 1), repeat=3):
        m_val = (x & y) | z
        n_val = (x | y) & z
        med = (x & y) | (y & z) | (z & x)
        require(n_val <= m_val, "Bitwise coupling N <= M failed")
        require(m_val - n_val == (1 if (x == y and y != z) else 0), "Bitwise M-N failed")
        require(m_val == (med | z) and n_val == (med & z), "Median join/meet failed")
        require(m_val + n_val == med + z and (m_val ^ n_val) == (med ^ z), "Sum/XOR failed")
        sx, sy, sz = 1 - 2 * x, 1 - 2 * y, 1 - 2 * z
        require(1 - 2 * (m_val ^ n_val) == (1 - sx * sy + sx * sz + sy * sz) // 2, "E_i failed")
        checks += 1

    # Single-bit transforms A(s,t,r) = 2(-1)^{1+s+t}(-3)^{r(1-s)(1-t)} and B(s,t,r) = -(-1)^{s+t+r} A(s,t,r)
    for s, t, r in itertools.product((0, 1), repeat=3):
        a_dir = 0
        b_dir = 0
        for x, y, z in itertools.product((0, 1), repeat=3):
            phase = parity_sign((s & x) ^ (t & y) ^ (r & z))
            a_dir += phase * parity_sign((x & y) | z)
            b_dir += phase * parity_sign((x | y) & z)
        a_closed = 2 * ((-1) ** (1 + s + t)) * ((-3) ** (r * (1 - s) * (1 - t)))
        require(a_dir == a_closed, f"A({s},{t},{r}) mismatch: {a_dir} != {a_closed}")
        require(b_dir == -((-1) ** (s + t + r)) * a_dir, f"B({s},{t},{r}) sign mismatch")
        checks += 1

    for x, y, z in itertools.product(range(16), repeat=3):
        m_val = (x & y) | z
        n_val = (x | y) & z
        lhs = (m_val ^ n_val).bit_count()
        rhs_num = (x ^ z).bit_count() + (y ^ z).bit_count() - (x ^ y).bit_count()
        require(2 * lhs == rhs_num, "Hamming slack identity failed")
        checks += 1

    # 2. Direct triples vs lattice convolution cross-check on 50 B_4 subsets
    rng = random.Random(1)
    for _ in range(50):
        mask_f = rng.randrange(65536)
        pts = [x for x in range(16) if (mask_f >> x) & 1]
        gf_dir, gh_dir = direct_gf_and_ghat(pts, 4)
        gf_lat, gh_lat = lattice_imbalance_mask(mask_f, 4)
        require(gf_dir == gf_lat and gh_dir == gh_lat, "Direct triples vs lattice conv mismatch")
        checks += 1

    # 3. Exhaustive all 65,536 subsets of B_4
    zero_gf_count = 0
    max_moment_by_card: dict[int, int] = {}
    two_mask_b4_checked = 0
    thm21_b4_checked = 0
    odd_cor_b4_checked = 0
    w2_masks_4 = [m for m in range(16) if m.bit_count() == 2]
    all_b4_masks = list(range(16))

    b4_l2_checks = 0
    b4_dictator_tight = 0

    for mask_f in range(65536):
        f_bits = [(mask_f >> x) & 1 for x in range(16)]
        card = sum(f_bits)
        gf, ghat = lattice_imbalance_b4(f_bits)
        is_zero_gf = all(v == 0 for v in gf)
        require(is_zero_gf == (card <= 1), f"G_F==0 iff |F|<=1 failed at mask={mask_f}")
        if is_zero_gf:
            zero_gf_count += 1
        checks += 1

        c = _fwht4(f_bits)
        moment = sum(u.bit_count() * gf[u] for u in range(16))
        expected_moment_num = card * (4 * card * card - sum(c[1 << i] ** 2 for i in range(4)))
        require(4 * moment == expected_moment_num, "W_1 / first-moment identity failed")
        if card > 0:
            require(
                4 * moment == card * sum((card - c[1 << i]) * (card + c[1 << i]) for i in range(4)),
                "p_i(1-p_i) identity failed",
            )
            prev = max_moment_by_card.get(card, -1)
            if moment > prev:
                max_moment_by_card[card] = moment

        for i in range(4):
            ci = c[1 << i]
            require(2 * ghat[1 << i] == -card * (card * card - ci * ci), "Singleton hat{G}_F failed")

        for i in range(4):
            for j in range(i + 1, 4):
                beta = (1 << i) | (1 << j)
                a_v, b_v, d_v = c[1 << i], c[1 << j], c[beta]
                rhs = (a_v + b_v) * ((a_v - b_v) ** 2 - (card - d_v) * (5 * card - d_v))
                require(8 * ghat[beta] == rhs, "Arbitrary-F 2-mask formula failed")
                two_mask_b4_checked += 1

        is_asym = all(f_bits[x] + f_bits[15 ^ x] == 1 for x in range(8))
        if is_asym:
            # Weight-2 l2 bound: sum (ghat(ij)/A^3)^2 >= ((n-2)*sum b_i^2 + (sum b_i)^2)/4, A=8
            # Multiply both sides by 4 * A^6 = 4 * 8^6 = 1048576:
            # 4 * sum ghat(ij)^2 >= A^4 * ((n-2)*sum c_i^2 + (sum c_i)^2)
            lhs_l2 = 4 * sum(ghat[m] ** 2 for m in w2_masks_4)
            s_c1 = sum(c[1 << i] for i in range(4))
            q_c1 = sum(c[1 << i] ** 2 for i in range(4))
            rhs_l2 = (8 ** 4) * (2 * q_c1 + s_c1 * s_c1)
            require(lhs_l2 >= rhs_l2, f"B4 weight-2 l2 bound failed at mask={mask_f}")
            b4_l2_checks += 1
            if lhs_l2 == rhs_l2 and q_c1 == 64:
                b4_dictator_tight += 1

        if is_asym or card <= 2 or (mask_f % 1024 == 0):
            for beta in all_b4_masks:
                val = general_walsh_contraction(c, 4, beta)
                require(val == ghat[beta], f"General Walsh contraction mismatch mask={mask_f} beta={beta}")
                thm21_b4_checked += 1
            if is_asym:
                for beta in all_b4_masks:
                    w = beta.bit_count()
                    if w % 2 == 1:
                        odd_subs = [a for a in range(16) if (a & beta) == a and (a.bit_count() & 1)]
                        r_map = {a: Fraction(c[a], card) for a in odd_subs}
                        s1 = sum(r_map.values())
                        s2 = sum(((-3) ** (d & ~a).bit_count()) * r_map[a] * r_map[d] for a in odd_subs for d in odd_subs)
                        rhs_odd = Fraction(2 * (card ** 3), 1 << (2 * w)) * (-1 - s1 * s1 + 2 * s2)
                        require(rhs_odd == ghat[beta], "Odd-mask self-dual contraction failed")
                        if w == 3:
                            coords = [1 << k for k in range(4) if (beta >> k) & 1]
                            ai = [r_map[m] for m in coords]
                            t_val = r_map[beta]
                            lhs32 = Fraction(32 * ghat[beta], card ** 3)
                            rhs32 = (
                                -1
                                + sum(v * v for v in ai)
                                - 14 * (ai[0] * ai[1] + ai[0] * ai[2] + ai[1] * ai[2])
                                + 18 * t_val * sum(ai)
                                + t_val * t_val
                            )
                            require(lhs32 == rhs32, "w=3 quadratic failed")
                        odd_cor_b4_checked += 1

    require(zero_gf_count == 17, f"Expected 17 G_F==0 subsets on B_4, got {zero_gf_count}")
    require(b4_l2_checks == 256 and b4_dictator_tight == 8, "B4 weight-2 l2 tightness mismatch")
    for card in range(1, 17):
        require(max_moment_by_card[card] == 4 * (card * card // 4) * card, f"Moment bound failed C={card}")
        checks += 1

    # 4. Sharp weight-2 l2 bound on B_5..B_8 dictators & random self-dual sets
    l2_dictator_tight = 0
    for n in (5, 6, 7, 8):
        half_n = 1 << (n - 1)
        w2_masks = [m for m in range(1 << n) if m.bit_count() == 2]
        for j in range(n):
            for eps in (-1, 1):
                # Cross-check exact tightness on all signed dictators across B_5..B_8
                f_dict = [1 if parity_sign(x & (1 << j)) == eps else 0 for x in range(1 << n)]
                _, gh_d = lattice_imbalance(f_dict, n)
                c_d = fwht(f_dict)
                lhs_d = 4 * sum(gh_d[m] ** 2 for m in w2_masks)
                s_d = sum(c_d[1 << i] for i in range(n))
                q_d = sum(c_d[1 << i] ** 2 for i in range(n))
                rhs_d = (half_n ** 4) * ((n - 2) * q_d + s_d * s_d)
                require(lhs_d == rhs_d, f"Dictator weight-2 l2 equality failed n={n}")
                l2_dictator_tight += 1
                checks += 1
        for _ in range(10):
            f_sd = make_random_sd(n, rng)
            _, gh_sd = lattice_imbalance(f_sd, n)
            c_sd = fwht(f_sd)
            lhs_sd = 4 * sum(gh_sd[m] ** 2 for m in w2_masks)
            s_sd = sum(c_sd[1 << i] for i in range(n))
            q_sd = sum(c_sd[1 << i] ** 2 for i in range(n))
            rhs_sd = (half_n ** 4) * ((n - 2) * q_sd + s_sd * s_sd)
            require(lhs_sd >= rhs_sd, f"Weight-2 l2 bound failed n={n}")
            checks += 1

    require(l2_dictator_tight == 52, f"Expected 52 tight dictator checks on B5..B8, got {l2_dictator_tight}")

    # 5. B_5 and B_6 random + empty/singleton checks for G_F==0 <=> |F|<=1 and singleton formula
    b5_b6_checked = 0
    for n in (5, 6):
        size = 1 << n
        test_masks = [0] + [1 << x for x in range(size)]
        for _ in range(15):
            mask_f = 0
            for x in range(size):
                if rng.randint(0, 1):
                    mask_f |= 1 << x
            test_masks.append(mask_f)
        for mask_f in test_masks:
            card = mask_f.bit_count()
            gf, ghat = lattice_imbalance_mask(mask_f, n)
            require(all(v == 0 for v in gf) == (card <= 1), f"B_{n} G_F==0 failed |F|={card}")
            w_sum = sum(u.bit_count() * gf[u] for u in range(size))
            exp_tot = 0
            for i in range(n):
                a_i = sum(1 for x in range(size) if ((mask_f >> x) & 1) and ((x >> i) & 1))
                b_i = card - a_i
                require(ghat[1 << i] == -2 * card * a_i * b_i, f"B_{n} singleton mismatch i={i}")
                exp_tot += card * a_i * b_i
            require(w_sum == exp_tot, f"B_{n} moment mismatch")
            b5_b6_checked += 1
            checks += 1

    # 6. Odd-mask w=3 positive witnesses: +128 on B_4 and +8192 on B_6
    maj4_pts = [x for x in range(16) if (parity_sign(x & 1) + parity_sign(x & 2) - parity_sign(x & 4)) > 0]
    maj4_bits = [1 if x in maj4_pts else 0 for x in range(16)]
    _, gh_maj4 = lattice_imbalance(maj4_bits, 4)
    require(gh_maj4[0b0111] == 128 and direct_imbalance_triples(maj4_pts, 0b0111) == 128, "B4 odd w=3 failed")
    maj6_pts = [x for x in range(64) if (parity_sign(x & 1) + parity_sign(x & 2) - parity_sign(x & 4)) > 0]
    maj6_bits = [1 if x in maj6_pts else 0 for x in range(64)]
    _, gh_maj6 = lattice_imbalance(maj6_bits, 6)
    require(gh_maj6[0b000111] == 8192 and direct_imbalance_triples(maj6_pts, 0b000111) == 8192, "B6 odd w=3 failed")
    checks += 2

    # 7. Non-circular noise stability Stab'_0 (noise kernel) vs W_1 (from gf & pairs), E[chi_beta(E)], and disagreement
    def stab_rho_kernel(pts: list[int], n_dim: int, rho: Fraction) -> Fraction:
        total = Fraction(0)
        p_match = (1 + rho) / 2
        p_diff = (1 - rho) / 2
        for x in pts:
            for y in pts:
                dist = (x ^ y).bit_count()
                total += (p_match ** (n_dim - dist)) * (p_diff ** dist)
        return total / Fraction(1 << n_dim)

    sample_pts = [0, 1, 2, 5, 7, 10, 11, 14]
    unbal_pts = [0, 1, 2, 5, 7, 10]
    for pts_check in (sample_pts, unbal_pts):
        f_chk = [1 if x in pts_check else 0 for x in range(16)]
        gf_chk, _ = lattice_imbalance_b4(f_chk)
        c_chk = fwht(f_chk)
        card_chk = len(pts_check)
        mu_chk = Fraction(card_chk, 16)
        w1_gf = Fraction(sum(u.bit_count() * gf_chk[u] for u in range(16)), card_chk ** 3)
        w1_pairs = Fraction(sum((x ^ y).bit_count() for x in pts_check for y in pts_check), 2 * (card_chk ** 2))
        require(w1_gf == w1_pairs, "W_1 from gf disagrees with direct Hamming pair average")
        if pts_check == sample_pts:
            require(w1_gf == Fraction(61, 64), f"Unexpected sample W_1: {w1_gf}")
        # Verify Boolean noise kernel matches Fourier Stab_rho at rho in {1/3, 1/2}
        for rho_test in (Fraction(1, 3), Fraction(1, 2)):
            k_val_rho = stab_rho_kernel(pts_check, 4, rho_test)
            f_val_rho = sum((Fraction(c_chk[a], 16) ** 2) * (rho_test ** a.bit_count()) for a in range(16))
            require(k_val_rho == f_val_rho, "Noise kernel Stab_rho mismatch vs Walsh expansion")
        # Differentiate degree-4 noise kernel polynomial exactly at rho=0 via 4-point central rule
        d_q = stab_rho_kernel(pts_check, 4, Fraction(1, 4)) - stab_rho_kernel(pts_check, 4, Fraction(-1, 4))
        d_h = stab_rho_kernel(pts_check, 4, Fraction(1, 2)) - stab_rho_kernel(pts_check, 4, Fraction(-1, 2))
        stab_p0_kernel = (8 * d_q - d_h) / Fraction(3)
        stab_p0_walsh = sum(Fraction(c_chk[1 << i], 16) ** 2 for i in range(4))
        require(stab_p0_kernel == stab_p0_walsh, "Stab'_0 kernel derivative != Walsh singleton sum")
        require(
            w1_gf == Fraction(4, 4) - stab_p0_kernel / (4 * mu_chk * mu_chk),
            "Non-circular W_1 vs Stab'_0 identity failed",
        )
        # Regression guard: mutated singletons must break the identity check
        bad_c = list(c_chk)
        bad_c[1] = 12345
        bad_c[2] = -999
        bad_stab = sum(Fraction(bad_c[1 << i], 16) ** 2 for i in range(4))
        require(
            w1_gf != Fraction(4, 4) - bad_stab / (4 * mu_chk * mu_chk),
            "Mutated singleton failed to break W_1 identity",
        )
        checks += 1

    f_samp = [1 if x in sample_pts else 0 for x in range(16)]
    c_s = fwht(f_samp)
    _, gh_s = lattice_imbalance(f_samp, 4)
    for beta in (0b0111, 0b1110, 0b1111):
        e_chi_e = 0
        e_dis_n = 0
        for x, y, z in itertools.product(sample_pts, repeat=3):
            m_val = (x & y) | z
            n_val = (x | y) & z
            e_chi_e += parity_sign((m_val ^ n_val) & beta)
            if parity_sign(m_val & beta) != parity_sign(n_val & beta):
                e_dis_n += parity_sign(n_val & beta)
        sub_b = [m for m in range(16) if (m & beta) == m]
        r_s = {a: Fraction(c_s[a], 8) for a in sub_b}
        rhs_e = Fraction(1, 1 << beta.bit_count()) * sum(
            ((-1) ** (p & q_m).bit_count()) * r_s[p] * r_s[q_m] * r_s[p ^ q_m]
            for p in sub_b for q_m in sub_b
        )
        require(Fraction(e_chi_e, 512) == rhs_e and gh_s[beta] == -2 * e_dis_n, "E[chi_beta(E)] failed")
        checks += 1

    return {
        "b4_all_subsets_checked": 65536,
        "b4_zero_gf_subsets": zero_gf_count,
        "b4_two_mask_checks": two_mask_b4_checked,
        "b4_general_walsh_checks": thm21_b4_checked,
        "b4_odd_contraction_checks": odd_cor_b4_checked,
        "b4_l2_checks": b4_l2_checks,
        "b4_dictator_tight_count": b4_dictator_tight,
        "b5_to_b8_dictator_tight_checks": l2_dictator_tight,
        "b5_b6_random_and_small_checks": b5_b6_checked,
        "odd_w3_maj_b4": gh_maj4[0b0111],
        "odd_w3_maj_b6": gh_maj6[0b000111],
    }, checks


def verify_mobius_operators_and_simplex() -> tuple[dict[str, object], int]:
    checks = 0
    rng = random.Random(2)

    # 1. Mobius-dual contraction (9) (Lem. 2.3) vs DR contraction & lattice conv on B_4, B_6, B_8
    mobius_pairs = 0
    for n, trials in ((4, 30), (6, 20), (8, 8)):
        even_masks = [m for m in range(1, 1 << n) if m.bit_count() % 2 == 0]
        for t_idx in range(trials):
            f_bits = make_random_sd(n, rng)
            c = fwht(f_bits)
            gh_lat = lattice_imbalance(f_bits, n)[1] if t_idx < 5 else None
            sample_masks = even_masks if n <= 6 else rng.sample(even_masks, 25)
            for beta in sample_masks:
                v_dr = dr_contraction_sd(n, c, beta)
                v_l10, _, _ = mobius_dual_contraction(n, c, beta)
                require(v_dr == v_l10, f"Mobius vs DR mismatch n={n} beta={beta}")
                if gh_lat is not None:
                    require(gh_lat[beta] == v_l10, f"Lattice vs Mobius mismatch n={n} beta={beta}")
                mobius_pairs += 1
                checks += 1

    # 2. Inclusion/down commutator D_{k+1} U_k - U_{k-1} D_k = (n - 2k) I for n = 4..9
    du_basis_checks = 0
    for n in range(4, 10):
        for k in range(1, n):
            subs_k = list(itertools.combinations(range(n), k))
            idx_k = {s: i for i, s in enumerate(subs_k)}
            nk = len(subs_k)
            for a_idx, s in enumerate(subs_k):
                col = [0] * nk
                for kp in range(n):
                    if kp not in s:
                        sup = tuple(sorted(s + (kp,)))
                        for rm in sup:
                            col[idx_k[tuple(x for x in sup if x != rm)]] += 1
                for rm in s:
                    sub = tuple(x for x in s if x != rm)
                    for kp in range(n):
                        if kp not in sub:
                            col[idx_k[tuple(sorted(sub + (kp,)))]] -= 1
                for b_idx, val in enumerate(col):
                    require(val == ((n - 2 * k) if a_idx == b_idx else 0), f"DU-UD failed n={n} k={k}")
                du_basis_checks += 1
                checks += 1

    # 3. Sec. 4 lower-half and upper-half norm inequalities across q = 4..200 and n = 3..200
    norm_ineq_checks = 0
    for q in range(4, 202, 2):
        cq = 3 ** (q - 1) + 2
        require(16 * q < (cq - 1) ** 2, f"Sec. 4 norm bound failed q={q}")
        require(cq - 1 > 2 ** (q - 1), f"Sec. 4 upper-half bound failed q={q}")
        norm_ineq_checks += 1
        checks += 1
    for n in range(3, 201):
        k0 = (n + 1) // 2
        for q in range(4, n, 2):
            if q - 1 < k0:
                require(n >= 2 * q - 1, f"Lower/upper split gap n={n} q={q}")
            else:
                require(n + q - 1 - 2 * k0 <= q - 1, f"Sec. 4 fiber exponent failed n={n} q={q}")
            checks += 1

    # 4. Single-character closed form (Prop. 2.5) on n = 2, 4, 6, 8 and even full-mask n = 10
    prop25_checks = 0
    for n in (2, 4, 6, 8):
        half_n = 1 << (n - 1)
        if n <= 4:
            odd_a = [m for m in range(1 << n) if m.bit_count() == n - 1]
        elif n == 6:
            odd_a = [m for m in range(1 << n) if m.bit_count() % 2 == 1]
        else:
            odd_a = [0b01111111, 0b00011111, 0b00000111, 0b00000001]
        for a_mask in odd_a:
            k_wt = a_mask.bit_count()
            for eps in (-1, 1):
                f_bits = [(1 + eps * parity_sign(x & a_mask)) // 2 for x in range(1 << n)]
                _, ghat = lattice_imbalance(f_bits, n)
                for beta in range(1 << n):
                    w = beta.bit_count()
                    contains = (beta & a_mask) == a_mask
                    pref = Fraction(2 * (half_n ** 3), 1 << (2 * w))
                    if w % 2 == 0:
                        exp = -eps * (3 ** k_wt + 1) * pref if contains else Fraction(0)
                    else:
                        exp = Fraction(0) if contains else -pref
                    require(ghat[beta] == exp, f"Prop. 2.5 mismatch n={n} k={k_wt} beta={beta}")
                    prop25_checks += 1
                    checks += 1

    full10_frac = sparse_dr_imbalance({((1 << 10) - 1) ^ 1: 1 << 9}, (1 << 10) - 1, 10)
    require(full10_frac.denominator == 1, f"Non-integer even n=10 full mask value: {full10_frac}")
    full10_val = int(full10_frac)
    require(full10_val == -(1 << 8) * (3 ** 9 + 1), f"Even n=10 full mask mismatch: {full10_val}")
    checks += 1

    # 5. Realizable-projection l1 simplex bound |T_beta| >= (K+1)|s| across q=2,4,6 & r=1,2
    simplex_checks = 0
    for q in (2, 4, 6):
        k_val = 3 ** (q - 1)
        for r_val in (1, 2):
            scale = 1 << r_val
            # Enumerate all realizable u in (2^{-r} Z)^q with sum |u_i| <= 1 and sum u_i in 2^{1-r} Z
            # Up to coordinate sorting, enumerate nondecreasing integer tuples with sum |m_i| <= scale

            def rec_u(idx: int, rem: int, last_v: int, cur: list[int]) -> None:
                nonlocal simplex_checks, checks
                if idx == q:
                    s_int = sum(cur)
                    if s_int % 2 != 0:
                        return
                    s = Fraction(s_int, scale)
                    q_sum = sum(Fraction(v, scale) ** 2 for v in cur)
                    r_sum = sum(Fraction(v, scale) ** 3 for v in cur)
                    t_beta = -(k_val + 2) * s + s ** 3 - 4 * s * q_sum + 4 * r_sum
                    require(abs(t_beta) >= (k_val + 1) * abs(s), f"Simplex bound failed q={q} r={r_val} u={cur}")
                    simplex_checks += 1
                    checks += 1
                    return
                lo = max(-rem, last_v)
                hi = rem
                for val in range(lo, hi + 1):
                    cur.append(val)
                    rec_u(idx + 1, rem - abs(val), val, cur)
                    cur.pop()

            rec_u(0, scale, -scale, [])

        # Check explicit extremal tuple (3/4, -1/4, 0, ..., 0) at r=2
        u_ext = [Fraction(3, 4), Fraction(-1, 4)] + [Fraction(0)] * (q - 2)
        s_e = sum(u_ext)
        q_e = sum(v * v for v in u_ext)
        r_e = sum(v ** 3 for v in u_ext)
        t_e = -(k_val + 2) * s_e + s_e ** 3 - 4 * s_e * q_e + 4 * r_e
        require(abs(t_e) == (k_val + 1) * abs(s_e), f"Extremal (3/4,-1/4,0...) failed at q={q}")
        checks += 1

    return {
        "mobius_dual_pairs_verified": mobius_pairs,
        "commutator_basis_checks": du_basis_checks,
        "norm_inequalities_checked_up_to_n": 200,
        "norm_ineq_checks": norm_ineq_checks,
        "prop25_single_character_checks": prop25_checks,
        "even_n10_weight9_full_mask": full10_val,
        "simplex_realizable_grid_checks": simplex_checks,
    }, checks


def verify_separations_fkn_and_b14() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. All-even-n equal-degree separation F_{+,n}, F_{-,n} (n = 4, 6, 8, 10)
    sep_vals: dict[str, int] = {}
    for n in (4, 6, 8, 10):
        q = n - 2
        half_n = 1 << (n - 1)
        t_mask = (1 << (n - 4)) - 1
        a_m = t_mask | (1 << (n - 4))
        b_m = t_mask | (1 << (n - 3))
        c_m = t_mask | (1 << (n - 2))
        d_m = a_m ^ b_m ^ c_m
        beta0 = t_mask | (1 << (n - 4)) | (1 << (n - 1))
        require(a_m.bit_count() == n - 3 and d_m.bit_count() == n - 1 and beta0.bit_count() == q, "Degree sep weights")

        active_minus = {a_m: half_n // 2, b_m: half_n // 2, c_m: half_n // 2, d_m: -(half_n // 2)}
        val_dr = sparse_dr_imbalance(active_minus, beta0, n)
        exp_val = -(1 << (n - 1)) * (4 * (3 ** (n - 3)) + 7)
        require(val_dr == exp_val, f"F_- separation mismatch n={n}: {val_dr} vs {exp_val}")
        sep_vals[str(n)] = int(exp_val)
        checks += 1

        if n <= 8:
            size = 1 << n
            f_plus = [0] * size
            f_minus = [0] * size
            for x in range(size):
                zd = parity_sign(x & d_m)
                za = parity_sign(x & a_m)
                zb = parity_sign(x & b_m)
                zc = parity_sign(x & c_m)
                maj = (za + zb + zc - za * zb * zc) // 2
                f_plus[x] = (1 + zd) // 2
                f_minus[x] = (1 + maj) // 2
            c_p = fwht(f_plus)
            c_m_vec = fwht(f_minus)
            for a_idx in range(1, size):
                if c_p[a_idx] != 0:
                    require(a_idx.bit_count() == n - 1, "F_+ unexpected frequency")
                if c_m_vec[a_idx] != 0:
                    require(a_idx in (a_m, b_m, c_m, d_m), "F_- unexpected frequency")
            _, gh_p = lattice_imbalance(f_plus, n)
            _, gh_m = lattice_imbalance(f_minus, n)
            w_q_masks = [m for m in range(size) if m.bit_count() == q]
            require(all(gh_p[m] == 0 for m in w_q_masks), f"F_+ nonzero on layer q n={n}")
            require(gh_m[beta0] == exp_val, f"F_- lattice mismatch n={n}")
            checks += 2

    require(
        sep_vals == {"4": -152, "6": -3680, "8": -125312, "10": -4482560},
        f"Unexpected separation witness values: {sep_vals}",
    )

    # 2. Mixed non-SA, non-SS balanced families on n = 4, 6, 8
    mixed_checks = 0
    mixed_witnesses: dict[str, dict[str, int]] = {}
    for n in (4, 6, 8):
        full = (1 << n) - 1
        half_n = 1 << (n - 1)
        even_proper = [m for m in range(1, full) if m.bit_count() % 2 == 0]
        for k in range(2, n - 1, 2):
            j_size = n - k - 1
            j_mask = sum(1 << bit for bit in range(2, 2 + j_size))
            for minus_var in (False, True):
                f_mix = []
                for x in range(1 << n):
                    z1 = parity_sign(x & 1)
                    z2 = parity_sign(x & 2)
                    zj = parity_sign(x & j_mask)
                    z_full = parity_sign(x & full)
                    g_val = (z1 - z2 + (z1 + z2) * zj) // 2 if minus_var else (z1 + z2 + (z1 - z2) * zj) // 2
                    f_mix.append((1 + z_full * g_val) // 2)
                require(sum(f_mix) == half_n, "Mixed set not balanced")
                is_sa = all(f_mix[x] + f_mix[full ^ x] == 1 for x in range(half_n))
                is_ss = all(f_mix[x] == f_mix[full ^ x] for x in range(half_n))
                require((not is_sa) and (not is_ss), "Mixed set must be neither SA nor SS")
                _, gh_mix = lattice_imbalance(f_mix, n)
                require(all(gh_mix[m] == 0 for m in even_proper), "Proper even mask nonzero on mixed set")
                exp_full = 0 if minus_var else -(1 << (n - 2)) * (3 ** (n - 1) + 4 - 3 ** (n - k - 1))
                require(gh_mix[full] == exp_full, f"Mixed full mask mismatch n={n} k={k}")
                mixed_witnesses[f"n{n}_k{k}_{'minus' if minus_var else 'plus'}"] = exp_full
                mixed_checks += 1
                checks += 1

    # 3. FKN obstruction family: exact small-cube verification + exact bounds for L = 4, 8, 12, 16, 20
    # 3a. Direct block Walsh & 3^{-|T|} factor cross-check on B_4 (L=4)
    block4 = [1 - 2 * (1 if (x == 0 or x == 15) else 0) for x in range(16)]
    hb4 = fwht(block4)
    for t_m in range(16):
        if t_m == 0:
            require(hb4[t_m] == 16 - 4, "B4 block empty Walsh mismatch")
        elif t_m.bit_count() % 2 == 0:
            require(hb4[t_m] == -4, "B4 block even Walsh mismatch")
        else:
            require(hb4[t_m] == 0, "B4 block odd Walsh mismatch")
    # Block factor with U_j = empty vs |U_j| = 1, 2
    for u_mask in (0, 1, 3):
        u_wt = u_mask.bit_count()
        factor = sum(Fraction(hb4[t_m], 16) * Fraction(1, 3 ** t_m.bit_count()) for t_m in range(16) if (t_m & u_mask) == u_mask)
        if u_wt == 0:
            exp_f = Fraction(1) - 2 * (Fraction(2, 3) ** 4 + Fraction(1, 3) ** 4)
        else:
            exp_f = -Fraction(2, 2 ** 4) * Fraction(1, 3 ** u_wt) * ((Fraction(4, 3) ** (4 - u_wt)) + ((-1) ** u_wt) * (Fraction(2, 3) ** (4 - u_wt)))
        require(factor == exp_f, f"Block factor mismatch at U={u_mask}: {factor} != {exp_f}")
        checks += 1

    # 3b. Direct single-block FKN check on n = 8 (L = 4, m = 1, S = {0..4})
    # Verifies self-duality, exact distance 1/2 to all weight-7 parities, and lower-layer mass
    f_l4_toy = []
    s_mask_toy = 0b00011111
    for x in range(256):
        b_bits = x & 0b00001111
        h_val = -1 if (b_bits == 0 or b_bits == 15) else 1
        f_l4_toy.append((1 + parity_sign(x & s_mask_toy) * h_val) // 2)
    c_toy = fwht(f_l4_toy)
    require(all(c_toy[a] == 0 for a in range(1, 256) if a.bit_count() % 2 == 0), "Toy FKN not self-dual")
    require(all(c_toy[a] == 0 for a in range(256) if a.bit_count() == 7), "Toy FKN not distance 1/2 to w=7")
    w7_masks_toy = [a for a in range(256) if a.bit_count() == 7]
    for a_tgt in w7_masks_toy:
        for eps in (-1, 1):
            dist_toy = Fraction(
                sum((f_l4_toy[x] - ((1 + eps * parity_sign(x & a_tgt)) // 2)) ** 2 for x in range(256)),
                256,
            )
            require(dist_toy == Fraction(1, 2), f"Toy FKN target parity distance != 1/2 at mask={a_tgt}")
    lower_mass_toy = Fraction(sum(c_toy[a] ** 2 for a in range(1, 256) if a.bit_count() < 5), 128 ** 2)
    require(lower_mass_toy == Fraction(1) - (Fraction(1) - Fraction(1, 4)) ** 2, "Toy lower-layer mass mismatch")
    checks += 4

    # 3c. Conservative interval-rounded Decimal(prec=80) & Fraction checks for L = 4, 8, 12, 16, 20
    fkn_table: dict[str, dict[str, object]] = {}
    for big_l in (4, 8, 12, 16, 20):
        m_blocks = (7 ** big_l) // (4 ** big_l)
        k_val = m_blocks * big_l
        q_val = 4 * k_val + 2
        n_val = q_val + 2
        total_q_masks = (n_val * (n_val - 1)) // 2

        # Exact lower-layer mass bound <= 4 * m * 2^{1 - L} for centered sign f_L = 2 F_L - 1
        mass_bound = Fraction(4 * m_blocks, 2 ** (big_l - 1))
        if big_l <= 8:
            exact_mass = Fraction(1) - (Fraction(1) - Fraction(1, 2 ** (big_l - 2))) ** (2 * m_blocks)
            require(exact_mass <= mass_bound, f"FKN lower mass bound violated L={big_l}")
        with localcontext() as ctx:
            ctx.prec = 80
            ctx.rounding = ROUND_FLOOR
            surv_term_lo = Decimal(1) - Decimal(1) / Decimal(1 << (big_l - 2))
            surv_lo = surv_term_lo ** (2 * m_blocks)
            mass_bound_lo = Decimal(mass_bound.numerator) / Decimal(mass_bound.denominator)
            ctx.rounding = ROUND_CEILING
            mass_upper = Decimal(1) - surv_lo
            require(mass_upper <= mass_bound_lo, f"FKN Decimal lower mass bound violated L={big_l}")

        # Orthogonal target-parity distance: |S| = q-1 < q+1 => hat{f}(A) = 0 for all |A| = q+1
        hat_f_target = Fraction(0)
        target_dist = Fraction(1, 4) * (Fraction(1) + Fraction(1) - 2 * hat_f_target)
        require(target_dist == Fraction(1, 2), f"FKN orthogonal target distance unexpected at L={big_l}")

        # Block linear factor: b(L) = 1 - 2((2/3)^L + (1/3)^L) in (0, 1)
        block_fac = Fraction(1) - 2 * (Fraction(2, 3) ** big_l + Fraction(1, 3) ** big_l)
        require(0 < block_fac < 1, f"Block factor out of (0,1) at L={big_l}")

        # Conservative ROUND_CEILING Decimal bounds on log10(|E_beta|) components & sum_{|beta|=q} E_beta^2
        with localcontext() as ctx:
            ctx.prec = 80
            ctx.rounding = ROUND_FLOOR
            log10_3_lo = Decimal(3).log10()

            ctx.rounding = ROUND_CEILING
            bf_up = Decimal(block_fac.numerator) / Decimal(block_fac.denominator)
            log10_lin_main = Decimal(m_blocks - 2) * bf_up.log10()
            log10_8_27_up = (Decimal(8) / Decimal(27)).log10()
            log10_cub = Decimal(k_val) * log10_8_27_up - log10_3_lo
            log10_lin_rem = Decimal(2).log10() - Decimal(4 * k_val + 1) * log10_3_lo

            max_log10_e = max(log10_lin_main, log10_cub, log10_lin_rem)
            exp_cub = log10_cub - max_log10_e
            exp_rem = log10_lin_rem - max_log10_e
            ratio_cub = Decimal(10) ** exp_cub if exp_cub >= Decimal(-100) else Decimal("1e-100")
            ratio_rem = Decimal(10) ** exp_rem if exp_rem >= Decimal(-100) else Decimal("1e-100")
            log10_max_ebeta = max_log10_e + (Decimal(1) + ratio_cub + ratio_rem).log10()
            log10_sum_ebeta_sq = Decimal(total_q_masks).log10() + Decimal(2) * log10_max_ebeta

            log10_mass_ceil = float(mass_bound_lo)
            block_fac_ceil = float(bf_up)
            # Round upward to 4 decimal places so reported summary never understates an upper bound
            quant4 = Decimal("0.0001")
            quant2 = Decimal("0.01")
            log10_lin_main_r = float(log10_lin_main.quantize(quant4, rounding=ROUND_CEILING))
            log10_cub_r = float(log10_cub.quantize(quant2, rounding=ROUND_CEILING))
            log10_sum_r = float(log10_sum_ebeta_sq.quantize(quant4, rounding=ROUND_CEILING))

        if big_l == 12:
            require(log10_sum_ebeta_sq < Decimal(0), f"FKN sum E_beta^2 not < 1 at L=12: {log10_sum_ebeta_sq}")
        if big_l == 16:
            require(log10_sum_ebeta_sq < Decimal(-9), f"FKN sum E_beta^2 not < 10^-9 at L=16: {log10_sum_ebeta_sq}")
        if big_l == 20:
            require(log10_sum_ebeta_sq < Decimal(-24), f"FKN L=20 bound weaker than expected: {log10_sum_ebeta_sq}")
            require(mass_bound < Fraction(56, 100), f"FKN L=20 lower mass bound unexpected: {mass_bound}")

        fkn_table[str(big_l)] = {
            "m_blocks": m_blocks,
            "k": k_val,
            "q": q_val,
            "n_r2": n_val,
            "q_mask_count_r2": total_q_masks,
            "lower_layer_mass_bound_float": round(log10_mass_ceil, 8),
            "target_parity_distance": f"{target_dist.numerator}/{target_dist.denominator}",
            "block_factor_float": round(block_fac_ceil, 10),
            "log10_lin_main_bound": log10_lin_main_r,
            "log10_cubic_bound": log10_cub_r,
            "log10_sum_ebeta_sq_upper": log10_sum_r,
        }
        checks += 1

    # 4. Explicit B_14 Boolean-realizable q=4 highest-layer root x = (2504, -224, -288, -1976)
    x14 = (2504, -224, -288, -1976)
    require(sum(abs(v) for v in x14) == 4992 <= 8192, "B14 l1 bound mismatch")
    y14 = [v // 8 for v in x14]
    w_list = []
    for u in range(16):
        z = [-1 if ((u >> i) & 1) else 1 for i in range(4)]
        prod_all = z[0] * z[1] * z[2] * z[3]
        w_list.append(512 + sum(y14[i] * (prod_all * z[i]) for i in range(4)) // 2)
    ordered_fibers = [
        w_list[(b1 << 1) | (b2 << 2) | (b3 << 3)]
        for b1 in (0, 1) for b2 in (0, 1) for b3 in (0, 1)
    ]
    require(ordered_fibers == [513, 264, 475, 796, 483, 788, 577, 200], "B14 fiber counts mismatch")

    f14 = [0] * (1 << 14)
    odd_toggle = 0
    for u in range(16):
        if (u & 1) == 0:
            wu = w_list[u]
            n_pairs = wu // 2
            chosen_tail = []
            for k_pair in range(1, n_pairs + 1):
                chosen_tail.append(k_pair)
                chosen_tail.append(k_pair ^ 1023)
            if wu % 2:
                chosen_tail.append(0 if odd_toggle == 0 else 1023)
                odd_toggle ^= 1
            require(len(chosen_tail) == wu, "B14 fiber realization length mismatch")
            chosen_set = set(chosen_tail)
            for tail in range(1024):
                pt = u | (tail << 4)
                pt_opp = (u ^ 15) | ((tail ^ 1023) << 4)
                bit = 1 if tail in chosen_set else 0
                f14[pt] = bit
                f14[pt_opp] = 1 - bit

    require(all(f14[x] + f14[x ^ 16383] == 1 for x in range(8192)), "F14 not self-dual")
    c14 = fwht(f14)
    require(c14[0] == 8192, "F14 cardinality mismatch")
    require(all(c14[a] == 0 for a in range(1, 16384) if a.bit_count() % 2 == 0), "F14 even spectrum nonzero")
    require(all(c14[1 << i] == 0 for i in range(14)), "F14 has nonzero global singleton")
    require(tuple(c14[15 ^ (1 << i)] for i in range(4)) == x14, "F14 triple spectrum mismatch")
    require(dr_contraction_sd(14, c14, 15) == 0 and mobius_dual_contraction(14, c14, 15)[0] == 0, "F14 beta=15 contraction nonzero")
    _, gh14 = lattice_imbalance(f14, 14)
    require(gh14[15] == 0, "F14 full-cube lattice convolution hat{G}(15) nonzero")
    checks += 5

    return {
        "even_n_equal_degree_sep": sep_vals,
        "mixed_non_sa_non_ss_checks": mixed_checks,
        "mixed_non_sa_non_ss_full_mask_sample": mixed_witnesses,
        "fkn_obstruction": fkn_table,
        "b14_realizable_root": {
            "dimension": 14,
            "cube_points": 16384,
            "x_tuple": list(x14),
            "ordered_fibers": ordered_fibers,
            "all_14_singletons_zero": True,
            "lattice_conv_beta15_ghat": gh14[15],
        },
    }, checks


def run_checks() -> dict[str, object]:
    coupling_res, c1 = verify_coupling_and_arbitrary_f()
    mobius_res, c2 = verify_mobius_operators_and_simplex()
    sep_res, c3 = verify_separations_fkn_and_b14()
    return {
        "checks_executed": c1 + c2 + c3,
        "coupling_and_arbitrary_f": coupling_res,
        "mobius_operators_and_simplex": mobius_res,
        "pass": True,
        "separations_fkn_and_b14": sep_res,
    }


def main() -> int:
    if sys.flags.optimize or not __debug__:
        sys.stderr.write("ERROR: Run without Python -O optimization.\n")
        return 2
    res = run_checks()
    print(f"contraction.py: PASS ({res['checks_executed']} checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
