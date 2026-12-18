"""Exhaustive B3..B5, sharp B6 design/576 stability, 52/68 defect orbits, and Sec. 5 resilient gap checks."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import itertools
import math
import random
import sys

from contraction import (
    _fwht4,
    direct_gf_and_ghat,
    fwht,
    general_walsh_contraction,
    lattice_imbalance,
    lattice_imbalance_b4,
    parity_sign,
    require,
)


def _lattice_imbalance_frac(f_vals: list[Fraction], n: int) -> tuple[list[Fraction], list[Fraction]]:
    """Exact Fraction lattice convolution for continuous self-dual functions."""
    size = 1 << n

    def sup_z(vec: list[Fraction]) -> list[Fraction]:
        a = list(vec)
        for bit in range(n):
            step = 1 << bit
            for m in range(size):
                if (m & step) == 0:
                    a[m] += a[m | step]
        return a

    def sup_m(vec: list[Fraction]) -> list[Fraction]:
        a = list(vec)
        for bit in range(n):
            step = 1 << bit
            for m in range(size):
                if (m & step) == 0:
                    a[m] -= a[m | step]
        return a

    def sub_z(vec: list[Fraction]) -> list[Fraction]:
        a = list(vec)
        for bit in range(n):
            step = 1 << bit
            for m in range(size):
                if m & step:
                    a[m] += a[m ^ step]
        return a

    def sub_m(vec: list[Fraction]) -> list[Fraction]:
        a = list(vec)
        for bit in range(n):
            step = 1 << bit
            for m in range(size):
                if m & step:
                    a[m] -= a[m ^ step]
        return a

    def fwht_f(vec: list[Fraction]) -> list[Fraction]:
        a = list(vec)
        for i in range(n):
            step = 1 << i
            stride = step << 1
            for base in range(0, size, stride):
                for j in range(base, base + step):
                    u = a[j]
                    v = a[j + step]
                    a[j] = u + v
                    a[j + step] = u - v
        return a

    sz = sup_z(f_vals)
    sb = sub_z(f_vals)
    lm = sub_m([u * v for u, v in zip(sub_z(sup_m([v * v for v in sz])), sb)])
    ln = sup_m([u * v for u, v in zip(sup_z(sub_m([v * v for v in sb])), sz)])
    gf = [u - v for u, v in zip(lm, ln)]
    return gf, fwht_f(gf)


def verify_b3_b4_b5_exhaustive() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. Exhaustive B_3 (16 self-dual functions)
    masks_w2_3 = (0b011, 0b101, 0b110)
    b3_sols = 0
    b3_gap = 10 ** 18
    for bits in range(16):
        f_bits = [0] * 8
        for p in range(4):
            bit = (bits >> p) & 1
            f_bits[p] = bit
            f_bits[7 ^ p] = 1 - bit
        _, gh = lattice_imbalance(f_bits, 3)
        mx = max(abs(gh[m]) for m in masks_w2_3)
        if mx == 0:
            c3 = fwht(f_bits)
            require(abs(c3[7]) == 4, "B3 non-parity solution found")
            b3_sols += 1
        elif mx < b3_gap:
            b3_gap = mx
        checks += 1
    require(b3_sols == 2 and b3_gap == 32, f"B3 mismatch: sols={b3_sols}, gap={b3_gap}")

    # 2. Exhaustive B_4: all 12,870 balanced sets (incl. 256 self-dual)
    w2_masks_4 = [m for m in range(16) if m.bit_count() == 2]
    asym_hist: Counter[int] = Counter()
    bal_zero = {"sym": 0, "asym": 0, "mixed": 0}
    full_table = {"sym": Counter(), "asym": Counter(), "mixed": Counter()}
    bal_total = 0
    for comb in itertools.combinations(range(16), 8):
        bal_total += 1
        f_bits = [0] * 16
        for pt in comb:
            f_bits[pt] = 1
        is_asym = all(f_bits[x] + f_bits[15 ^ x] == 1 for x in range(8))
        is_sym = all(f_bits[x] == f_bits[15 ^ x] for x in range(8))
        _, gh = lattice_imbalance_b4(f_bits)
        d4 = max(abs(gh[m]) for m in w2_masks_4)
        if is_asym:
            asym_hist[d4] += 1
        if d4 == 0:
            c4 = _fwht4(f_bits)
            require(all(c4[1 << i] == 0 for i in range(4)), "Balanced B4 D4=0 must have c1=0")
            cls = "sym" if is_sym else ("asym" if is_asym else "mixed")
            bal_zero[cls] += 1
            full_table[cls][gh[15]] += 1
        checks += 1

    require(bal_total == 12870 and sum(asym_hist.values()) == 256, "B4 balanced/SD counts mismatch")
    require(dict(asym_hist) == {0: 8, 152: 56, 160: 72, 256: 8, 304: 56, 320: 56}, "B4 SD gap histogram mismatch")
    require(bal_zero == {"sym": 70, "asym": 8, "mixed": 144}, "B4 balanced zero breakdown mismatch")
    require(
        dict(full_table["sym"]) == {0: 70}
        and dict(full_table["asym"]) == {-112: 4, 112: 4}
        and dict(full_table["mixed"]) == {-160: 6, -112: 24, -96: 6, 0: 72, 96: 6, 112: 24, 160: 6},
        "B4 balanced full-mask table mismatch",
    )

    # Gap-152 witness (1 + Maj(z1, z123, z124)) / 2
    wit4 = [
        (1 + (1 if (parity_sign(x & 1) + parity_sign(x & 0b0111) + parity_sign(x & 0b1011)) > 0 else -1)) // 2
        for x in range(16)
    ]
    _, gh_w4 = lattice_imbalance_b4(wit4)
    require(max(abs(gh_w4[m]) for m in w2_masks_4) == 152, "B4 gap-152 witness mismatch")
    checks += 1

    # 3. Exhaustive B_5 (65,536 self-dual functions) using derived 3^8 projection LUT
    u4 = range(16)
    k4_terms = [
        (i, j, k, (1 if i == j else 2) * (parity_sign(15 & ((i & j) | k)) - parity_sign(15 & ((i | j) & k))))
        for i in u4
        for j in range(i + 1)
        for k in u4
        if parity_sign(15 & ((i & j) | k)) != parity_sign(15 & ((i | j) & k))
    ]
    pow3 = [3 ** i for i in range(8)]
    imbal4_lut = [0] * (3 ** 8)
    for v in itertools.product((0, 1, 2), repeat=8):
        idx = sum(v[i] * pow3[i] for i in range(8))
        w = v + tuple(2 - b for b in v[::-1])
        imbal4_lut[idx] = sum(w[i] * w[j] * w[k] * d for i, j, k, d in k4_terms)

    def drop_bit(x: int, k: int) -> int:
        return (x & ((1 << k) - 1)) | ((x >> (k + 1)) << k)

    m_lo_w4: list[list[int]] = []
    m_hi_w4: list[list[int]] = []
    for k in range(5):
        ml = [0] * 256
        mh = [0] * 256
        for bv in range(256):
            acc_l = 0
            acc_h = 0
            for b in range(8):
                xl = b if ((bv >> b) & 1) else (31 - b)
                ul = drop_bit(xl, k)
                if ul < 8:
                    acc_l += pow3[ul]
                xh = (8 + b) if ((bv >> b) & 1) else (31 - (8 + b))
                uh = drop_bit(xh, k)
                if uh < 8:
                    acc_h += pow3[uh]
            ml[bv] = acc_l
            mh[bv] = acc_h
        m_lo_w4.append(ml)
        m_hi_w4.append(mh)

    lut_5_2 = {
        (a, b): ((a + b) * ((a - b) ** 2 - 1280)) // 8
        for a in range(-16, 17, 2)
        for b in range(-16, 17, 2)
    }
    s_lo = [[sum(parity_sign((1 << k) & (p if ((bv >> p) & 1) else (31 - p))) for p in range(8)) for bv in range(256)] for k in range(5)]
    s_hi = [[sum(parity_sign((1 << k) & ((8 + p) if ((bv >> p) & 1) else (31 - (8 + p)))) for p in range(8)) for bv in range(256)] for k in range(5)]

    # Cross-check LUTs against full lattice_imbalance on 50 deterministic random functions + both Maj witnesses
    rng = random.Random(4)
    masks_w4_5 = [31 ^ (1 << k) for k in range(5)]
    masks_w2_5 = [m for m in range(32) if m.bit_count() == 2]
    maj5_bits = sum((1 << p) for p in range(16) if p.bit_count() <= 2)
    anti_maj5_bits = 65535 ^ maj5_bits
    sample_b5 = [maj5_bits, anti_maj5_bits, 0, 65535] + [rng.randrange(65536) for _ in range(50)]
    for b5 in sample_b5:
        f_b5 = [0] * 32
        for p in range(16):
            bit = (b5 >> p) & 1
            f_b5[p] = bit
            f_b5[31 ^ p] = 1 - bit
        _, gh_dir = lattice_imbalance(f_b5, 5)
        lo, hi = b5 & 0xFF, (b5 >> 8) & 0xFF
        for k in range(5):
            require(imbal4_lut[m_lo_w4[k][lo] + m_hi_w4[k][hi]] == gh_dir[masks_w4_5[k]], "B5 LUT w4 mismatch")
        cs = [s_lo[k][lo] + s_hi[k][hi] for k in range(5)]
        for i in range(5):
            for j in range(i + 1, 5):
                require(lut_5_2[(cs[i], cs[j])] == gh_dir[(1 << i) | (1 << j)], "B5 LUT w2 mismatch")
        checks += 1

    l0, l1, l2, l3, l4 = m_lo_w4
    h0, h1, h2, h3, h4 = m_hi_w4
    sl0, sl1, sl2, sl3, sl4 = s_lo
    sh0, sh1, sh2, sh3, sh4 = s_hi

    w4_zeros: list[int] = []
    w2_zeros: list[int] = []
    c1_zeros: list[int] = []
    gap_w4 = 10 ** 18
    gap_w4_wits: list[int] = []
    gap_w2 = 10 ** 18

    for hi in range(256):
        hv0, hv1, hv2, hv3, hv4 = h0[hi], h1[hi], h2[hi], h3[hi], h4[hi]
        ch0, ch1, ch2, ch3, ch4 = sh0[hi], sh1[hi], sh2[hi], sh3[hi], sh4[hi]
        base = hi << 8
        for lo in range(256):
            bits = base | lo
            mx4 = max(
                abs(imbal4_lut[l0[lo] + hv0]),
                abs(imbal4_lut[l1[lo] + hv1]),
                abs(imbal4_lut[l2[lo] + hv2]),
                abs(imbal4_lut[l3[lo] + hv3]),
                abs(imbal4_lut[l4[lo] + hv4]),
            )
            a0 = sl0[lo] + ch0
            a1 = sl1[lo] + ch1
            a2 = sl2[lo] + ch2
            a3 = sl3[lo] + ch3
            a4 = sl4[lo] + ch4
            mx2 = max(
                abs(lut_5_2[(a0, a1)]),
                abs(lut_5_2[(a0, a2)]),
                abs(lut_5_2[(a0, a3)]),
                abs(lut_5_2[(a0, a4)]),
                abs(lut_5_2[(a1, a2)]),
                abs(lut_5_2[(a1, a3)]),
                abs(lut_5_2[(a1, a4)]),
                abs(lut_5_2[(a2, a3)]),
                abs(lut_5_2[(a2, a4)]),
                abs(lut_5_2[(a3, a4)]),
            )
            if mx4 == 0:
                w4_zeros.append(bits)
            else:
                if mx4 < gap_w4:
                    gap_w4 = mx4
                    gap_w4_wits = [bits]
                elif mx4 == gap_w4:
                    gap_w4_wits.append(bits)

            if mx2 == 0:
                w2_zeros.append(bits)
            elif mx2 < gap_w2:
                gap_w2 = mx2

            if a0 == 0 and a1 == 0 and a2 == 0 and a3 == 0 and a4 == 0:
                c1_zeros.append(bits)

    require(len(w4_zeros) == 2, f"B5 w4 zeros={len(w4_zeros)} != 2")
    for b_sol in w4_zeros:
        f_sol = [0] * 32
        for p in range(16):
            bit = (b_sol >> p) & 1
            f_sol[p] = bit
            f_sol[31 ^ p] = 1 - bit
        c_sol = fwht(f_sol)
        require(abs(c_sol[31]) == 16 and sum(v != 0 for v in c_sol[1:]) == 1, "B5 w4 sol not parity")
    require(gap_w4 == 32 and set(gap_w4_wits) == {maj5_bits, anti_maj5_bits}, "B5 w4 gap/witnesses mismatch")
    require(w2_zeros == c1_zeros and len(w2_zeros) == 222 and gap_w2 == 632, "B5 w2 zeros/gap mismatch")
    checks += 65536

    return {
        "b3_sd_total": 16,
        "b3_w2_solutions": b3_sols,
        "b3_w2_gap": b3_gap,
        "b4_sd_total": 256,
        "b4_sd_solutions": 8,
        "b4_sd_gap": 152,
        "b4_balanced_total": bal_total,
        "b4_balanced_w2_zeros": bal_zero,
        "b5_sd_total": 65536,
        "b5_w4_solutions": len(w4_zeros),
        "b5_w4_gap": gap_w4,
        "b5_w4_gap_witnesses": 2,
        "b5_w2_solutions": len(w2_zeros),
        "b5_w2_gap": gap_w2,
    }, checks


def verify_b6_sharp_stability() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. Raw 5^8 local polynomial & all cutoffs E in {0, 48, 88, 96, 104, 568, 576, 608}
    def rep4(x: int) -> int:
        return min(x, 15 - x)

    poly: Counter[tuple[int, ...]] = Counter()
    for x, y, z in itertools.product(range(16), repeat=3):
        g = parity_sign((x & y) | z) - parity_sign((x | y) & z)
        if g == 0:
            continue
        x_tup = (x, y, z)
        for b in range(8):
            j_list = [x_tup[i] for i in range(3) if (b >> i) & 1]
            key = tuple(sorted(map(rep4, j_list)))
            poly[key] += g * (2 ** (3 - len(j_list))) * ((-1) ** sum(v >= 8 for v in j_list))

    lin = [(k, *j) for j, k in poly.items() if k and len(j) == 1]
    cub = [(k, *j) for j, k in poly.items() if k and len(j) == 3]
    require(len(lin) + len(cub) == 50 and math.gcd(*poly.values()) == 8, "B6 poly structure mismatch")
    require(
        sorted((i, k) for k, i in lin) == [(0, -2176), (1, 768), (2, 768), (4, 768), (7, -768)],
        "B6 linear part mismatch",
    )

    def extend_u(u_set: set[tuple[int, ...]]) -> set[tuple[int, ...]]:
        return {
            v + (b,)
            for v in u_set
            for b in range(v[-1], 33, 2)
            if sum(x * x for x in v) + b * b <= 1024
            and all((v[:i] + v[i + 1 :] + (b,)) in u_set for i in range(len(v)))
        }

    # Build Horner-grouped compiled fast scanner for all 5^8 raw polynomial arrays
    # Extract polynomial coefficients cleanly via dict[tuple, int] for Horner nesting over d4..d7
    terms_dict: dict[tuple[int, ...], int] = {}
    for k, i in lin:
        terms_dict[(i,)] = terms_dict.get((i,), 0) + k
    for k, i, j, l in cub:
        key = tuple(sorted((i, j, l)))
        terms_dict[key] = terms_dict.get(key, 0) + k

    def _horner(td: dict[tuple[int, ...], int], idx: int = 0) -> str:
        if not td:
            return "0"
        if idx == 8:
            return str(td.get((), 0))
        by_p: dict[int, dict[tuple[int, ...], int]] = {}
        for m_k, c_v in td.items():
            p_cnt = m_k.count(idx)
            rem_k = tuple(v for v in m_k if v != idx)
            by_p.setdefault(p_cnt, {})[rem_k] = c_v
        parts = []
        for p_cnt in sorted(by_p):
            sub_e = _horner(by_p[p_cnt], idx + 1)
            if sub_e == "0":
                continue
            if p_cnt == 0:
                parts.append(sub_e)
            elif p_cnt == 1:
                parts.append(f"d{idx}*({sub_e})")
            else:
                parts.append(f"(d{idx}**{p_cnt})*({sub_e})")
        return "(" + " + ".join(parts) + ")" if parts else "0"

    # Outer d0..d3, inner d4..d7 using Horner form on remaining vars!
    # Split terms by (d4..d7) tuple so d0..d3 evaluates half_L ONCE per 625 outer tuples!
    outer_groups: dict[tuple[int, ...], dict[tuple[int, ...], int]] = defaultdict(dict)
    for m_k, c_v in terms_dict.items():
        if c_v == 0:
            continue
        hi_k = tuple(v for v in m_k if v >= 4)
        lo_k = tuple(v for v in m_k if v < 4)
        outer_groups[hi_k][lo_k] = c_v

    # Notice hi_k = () is purely d0..d3 (625 values); non-empty hi_k has coef depending only on d0..d3!
    const_hi_expr = _horner(outer_groups.get((), {}), 0)
    var_names = []
    pre_assigns = []
    inner_terms = ["c_base"]
    for idx_g, (hi_k, lo_dict) in enumerate(sorted(outer_groups.items())):
        if not hi_k:
            continue
        vname = f"g{idx_g}"
        pre_assigns.append(f"                    {vname} = {_horner(lo_dict, 0)}")
        mul_hi = "*".join(f"d{v}" for v in hi_k)
        inner_terms.append(f"{vname}*{mul_hi}")
    pre_block = "\n".join(pre_assigns)
    inner_expr = " + ".join(inner_terms)

    scan_src = f"""def _scan_5pow8():
    w_records = []
    e96_aligned = []
    arr_hist = {{}}
    r5 = (-2, -1, 0, 1, 2)
    for d0 in r5:
        for d1 in r5:
            for d2 in r5:
                for d3 in r5:
                    s0_l = d0 - d1 + d2 - d3
                    s1_l = d0 + d1 - d2 - d3
                    s2_l = d0 + d1 + d2 + d3
                    c_base = {const_hi_expr}
{pre_block}
                    for d4 in r5:
                        for d5 in r5:
                            for d6 in r5:
                                for d7 in r5:
                                    s_val = {inner_expr}
                                    m_val = s_val if s_val >= 0 else -s_val
                                    if m_val & 7:
                                        raise RuntimeError("5^8 value not divisible by 8")
                                    arr_hist[m_val] = arr_hist.get(m_val, 0) + 1
                                    if m_val <= 608:
                                        s2_r = d4 + d5 + d6 + d7
                                        c0 = 2 * (s0_l + d4 - d5 + d6 - d7)
                                        c1 = 2 * (s1_l + d4 + d5 - d6 - d7)
                                        c2 = 2 * (s2_l - s2_r)
                                        c3 = 2 * (s2_l + s2_r)
                                        if c0 <= c1 <= c2 <= c3:
                                            w_records.append((m_val, (c0, c1, c2, c3), d0))
                                            if m_val <= 96 and c0 == 0 and c1 == 0 and c2 == 0 and c3 == 16:
                                                e96_aligned.append((m_val, (d0, d1, d2, d3, d4, d5, d6, d7)))
    return w_records, arr_hist, e96_aligned
"""
    ns_eval: dict[str, object] = {}
    exec(compile(scan_src, "<b6_scan>", "exec"), ns_eval)
    w_records, raw_hist, e96_aligned = ns_eval["_scan_5pow8"]()
    arr_hist: Counter[int] = Counter(raw_hist)
    checks += 390625

    # P1-3 / C04: At E <= 96, every local array realizing (0,0,0,16) forces opposite triple t_3 = -8,
    # and the resulting aligned zero-face (0,0,0,0) with t=(-8,-8,-8,-8) gives |hat{G}([4])| = 7360 > 96
    require(len(e96_aligned) == 3, f"Expected 3 local arrays for (0,0,0,16) at E<=96, got {len(e96_aligned)}")
    for m_al, d_tup in e96_aligned:
        w_loc = [2 + dv for dv in d_tup] + [2 - dv for dv in reversed(d_tup)]
        c_loc = _fwht4(w_loc)
        require(m_al == 0 and tuple(c_loc[1 << i] for i in range(4)) == (0, 0, 0, 16), "Unexpected E<=96 aligned singleton")
        require(c_loc[7] == -8, f"Expected forced opposite triple -8, got {c_loc[7]}")
    c_aligned_bad = [0] * 16
    c_aligned_bad[0] = 32
    for t_m in (7, 11, 13, 14):
        c_aligned_bad[t_m] = -8
    w_aligned_bad = [v // 16 for v in _fwht4(c_aligned_bad)]
    require(all(0 <= wv <= 4 for wv in w_aligned_bad), "Aligned all-(-8) zero face not locally realizable")
    ghat_aligned_bad = sum(
        w_aligned_bad[u] * w_aligned_bad[v] * w_aligned_bad[t]
        * (parity_sign(((u & v) | t) & 15) - parity_sign(((u | v) & t) & 15))
        for u, v, t in itertools.product(range(16), repeat=3)
    )
    require(abs(ghat_aligned_bad) == 7360 > 96, f"Expected 7360 > 96, got {ghat_aligned_bad}")
    checks += 2

    cutoff_table: dict[str, list[int]] = {}
    for e_cut in (0, 48, 88, 96, 104, 568, 576, 608):
        w_e = {a for m_v, a, _ in w_records if m_v <= e_cut}
        v_e = extend_u(w_e)
        b_e = extend_u(v_e)
        n_arr = sum(cnt for m_v, cnt in arr_hist.items() if m_v <= e_cut)
        cutoff_table[str(e_cut)] = [n_arr, len(w_e), len(v_e), len(b_e)]

    require(cutoff_table["0"] == [3481, 86, 4, 4], "Cutoff 0 mismatch")
    require(cutoff_table["96"] == [9185, 218, 6, 4], "Cutoff 96 mismatch")
    require(cutoff_table["104"] == [9473, 226, 8, 6], "Cutoff 104 mismatch")
    require(cutoff_table["576"] == [42043, 672, 261, 86], "Cutoff 576 mismatch")
    require(cutoff_table["608"] == [43875, 688, 283, 96], "Cutoff 608 mismatch")
    checks += 5

    # 2. Full radius-two reconstruction at E = 608
    w608: defaultdict[tuple[int, int, int, int], set[int]] = defaultdict(set)
    for _, a, d0 in w_records:
        w608[a].add(d0)
    b608 = extend_u(extend_u(set(w608.keys())))
    c608 = [a for a in b608 if a <= tuple(-x for x in a[::-1])]
    require(len(c608) == 50, "Expected 50 at E=608")

    i6 = range(6)
    r6 = list(itertools.combinations(i6, 2))
    t6 = [x for x in range(64) if x.bit_count() == 3 and (x & 1)]

    def singles(y_map: dict[int, int]) -> tuple[int, ...]:
        return tuple(sum(v * parity_sign((1 << i) & x) for x, v in y_map.items()) for i in i6)

    midd: defaultdict[tuple[int, ...], list[dict[int, int]]] = defaultdict(list)
    for y in itertools.product((-1, 1), repeat=10):
        y_map = dict(zip(t6, y))
        midd[singles(y_map)].append(y_map)

    cnt = [0, 0, 0, 0, 0]
    all_recon_d6: Counter[int] = Counter()
    out_surv: Counter[tuple[int, int]] = Counter()
    masks4 = [b for b in range(64) if b.bit_count() == 4]
    masks5 = [b for b in range(64) if b.bit_count() == 5]

    for a in c608:
        j_sets = [w608[tuple(a[i] for i in i6 if i not in r)] for r in r6]
        for d in itertools.product(*j_sets):
            cnt[0] += 1
            for h in itertools.product((-1, 1), repeat=7):
                y_map = {0: h[0], **{1 << i: -h[i + 1] for i in i6}}
                ok = True
                for k_val, (i, j) in zip(d, r6):
                    v = 2 * k_val - h[0] + h[i + 1] + h[j + 1]
                    if abs(v) != 1:
                        ok = False
                        break
                    y_map[(1 << i) | (1 << j)] = v
                if not ok:
                    continue
                cnt[1] += 1
                rest = tuple(p - r for p, r in zip(a, singles(y_map)))
                if sum(rest) != 0:
                    continue
                cnt[2] += 1
                if rest in midd:
                    cnt[3] += 1
                for z_map in midd.get(rest, ()):
                    cnt[4] += 1
                    f_pts = [x if v > 0 else (x ^ 63) for x, v in (y_map | z_map).items()]
                    f_vec = [0] * 64
                    for pt in f_pts:
                        f_vec[pt] = 1
                    _, gh_z = lattice_imbalance(f_vec, 6)
                    m_z = max(abs(gh_z[b]) for b in masks4)
                    # Run direct_gf_and_ghat on ALL 69 reconstructions BEFORE D_6 <= 608 filtering
                    _, gh_dir = direct_gf_and_ghat(f_pts, 6)
                    m_dir = max(abs(gh_dir[b]) for b in masks4)
                    require(m_dir == m_z, "Direct triples vs lattice conv mismatch in B6 recon")
                    all_recon_d6[m_z] += 1
                    if m_z <= 608:
                        c_vec = fwht(f_vec)
                        p5 = max(abs(c_vec[b]) for b in masks5)
                        out_surv[(m_z, p5)] += 1
                    checks += 1

    require(cnt == [50, 204, 36, 20, 69], f"B6 reconstruction counts mismatch: {cnt}")
    require(
        dict(sorted(all_recon_d6.items())) == {0: 12, 576: 12, 608: 2, 640: 12, 984: 6, 1016: 6, 1024: 6, 1048: 1, 1696: 12},
        f"B6 all-69 D_6 histogram mismatch: {all_recon_d6}",
    )
    require(dict(out_surv) == {(0, 32): 12, (576, 2): 12, (608, 16): 2}, f"B6 spectrum mismatch: {out_surv}")
    checks += 3

    # 3. Exhaustive C(20, 10) = 184,756 2-(6,3,2) designs -> 12 designs -> 24 extremizers (D_6 = 576, d = 15/32)
    triples6 = [x for x in range(64) if x.bit_count() == 3]
    pairs2 = [(1 << i) | (1 << j) for i in range(6) for j in range(i + 1, 6)]
    triple_packed = [sum(1 << (4 * pi) for pi, p2 in enumerate(pairs2) if (t & p2) == p2) for t in triples6]
    target_packed = sum(2 << (4 * pi) for pi in range(15))
    designs: list[tuple[int, ...]] = []
    comb_total = 0
    for idx_comb in itertools.combinations(range(20), 10):
        comb_total += 1
        acc = (
            triple_packed[idx_comb[0]] + triple_packed[idx_comb[1]] + triple_packed[idx_comb[2]]
            + triple_packed[idx_comb[3]] + triple_packed[idx_comb[4]] + triple_packed[idx_comb[5]]
            + triple_packed[idx_comb[6]] + triple_packed[idx_comb[7]] + triple_packed[idx_comb[8]]
            + triple_packed[idx_comb[9]]
        )
        if acc == target_packed:
            designs.append(tuple(triples6[i] for i in idx_comb))
    require(comb_total == 184756 and len(designs) == 12, f"Design count mismatch: {len(designs)}")

    extremizers: set[tuple[int, ...]] = set()
    for d_blocks in designs:
        base_pts = [x for x in range(64) if x.bit_count() > 3] + list(d_blocks)
        for comp in (False, True):
            pts = [x ^ 63 for x in base_pts] if comp else base_pts
            f_vec = [0] * 64
            for pt in pts:
                f_vec[pt] = 1
            require(all(f_vec[x] + f_vec[x ^ 63] == 1 for x in range(32)), "Design not self-dual")
            c_vec = fwht(f_vec)
            _, gh_z = lattice_imbalance(f_vec, 6)
            require(all(abs(gh_z[b]) == 576 for b in masks4), "Design D_6 != 576")
            max_c5 = max(abs(c_vec[m]) for m in masks5)
            dist = Fraction(1, 2) * (Fraction(1) - Fraction(max_c5, 32))
            require(dist == Fraction(15, 32) and dist == Fraction(5, 6144) * 576, "Design sharpness mismatch")
            if not comp:
                require(all(c_vec[1 << i] == -10 for i in range(6)), "Design c1 != -10")
                require(all(c_vec[m] == -2 for m in masks5), "Design c5 != -2")
                bset = set(d_blocks)
                require(all(c_vec[t] == (6 - 8 * (1 if t in bset else 0)) for t in triples6), "Design c3 mismatch")
            extremizers.add(tuple(sorted(pts)))
    require(len(extremizers) == 24, f"Expected 24 design extremizers, got {len(extremizers)}")
    checks += comb_total + 24

    # 4. All 12 * 32 = 384 single-pair indicator perturbations on B_6
    pert_checked = 0
    pert_d6_counts: Counter[int] = Counter()
    for a in masks5:
        for eps in (-1, 1):
            f0 = [x for x in range(64) if parity_sign(x & a) == eps]
            for rx in f0:
                fp = [x for x in f0 if x != rx] + [rx ^ 63]
                f_vec = [0] * 64
                for pt in fp:
                    f_vec[pt] = 1
                _, gh_p = lattice_imbalance(f_vec, 6)
                for b in masks4:
                    r_wt = (rx & b).bit_count()
                    exp_v = (2176, -768, 0, 768, -2176)[r_wt]
                    require(gh_p[b] == exp_v, "1-pair perturbation formula mismatch")
                pert_d6_counts[max(abs(gh_p[b]) for b in masks4)] += 1
                pert_checked += 1
                checks += 1
    require(pert_checked == 384 and dict(pert_d6_counts) == {768: 120, 2176: 264}, "384 perturbations mismatch")

    # 5. Continuous self-dual B_6 exact zero example
    f_cont = [
        Fraction(
            1
            + parity_sign(x & 63)
            * Fraction(
                (parity_sign(x & 1) - parity_sign(x & 2))
                * (parity_sign(x & 4) - parity_sign(x & 8))
                * (parity_sign(x & 16) - parity_sign(x & 32)),
                8,
            ),
            2,
        )
        for x in range(64)
    ]
    require(all(Fraction(0) <= v <= Fraction(1) and v + f_cont[x ^ 63] == 1 for x, v in enumerate(f_cont)), "Continuous f invalid")
    _, gh_cont = _lattice_imbalance_frac(f_cont, 6)
    require(all(gh_cont[b] == 0 for b in masks4), "Continuous B_6 example nonzero on w=4")
    checks += 1

    # 6. Two-defect rigidity (Sec. 7.2: 52 distinct unordered S_6-orbits / 68 ordered configs) & 4 unbalanced B_6 searches
    def project_mask_bits(x: int, cols: list[int]) -> int:
        out = 0
        for idx_c, cbit in enumerate(cols):
            if (x >> cbit) & 1:
                out |= 1 << idx_c
        return out

    def canon_pair_orbit(p1: int, p2: int) -> tuple[int, int, int]:
        return min(
            (a.bit_count(), b.bit_count(), (a & b).bit_count())
            for a in (p1, p1 ^ 63)
            for b in (p2, p2 ^ 63)
        )

    def canon_unordered_two_orbit(p1: int, p2: int) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
        return min(
            tuple(sorted([
                (a.bit_count(), b.bit_count(), (a & b).bit_count()),
                (b.bit_count(), a.bit_count(), (a & b).bit_count()),
            ]))
            for a in (p1, p1 ^ 63)
            for b in (p2, p2 ^ 63)
        )

    # Confirm exact S_6 action gives 52 unordered orbits (4 + 4 + 12 + 12 + 20) vs 68 ordered configurations
    perms_s6 = list(itertools.permutations(range(6)))

    def act_pair_s6(p_idx: int, perm: tuple[int, ...]) -> int:
        out = 0
        for i in range(6):
            if (p_idx >> i) & 1:
                out |= 1 << perm[i]
        return min(out, 63 ^ out)

    def count_s6_orbits(states: list[tuple[tuple[int, int], ...]]) -> int:
        seen_st: set[tuple[tuple[int, int], ...]] = set()
        orb_cnt = 0
        for st in states:
            if st in seen_st:
                continue
            orb_cnt += 1
            for pm in perms_s6:
                seen_st.add(tuple(sorted((act_pair_s6(p, pm), sg) for p, sg in st)))
        return orb_cnt

    orb_1f = count_s6_orbits([((p, 1),) for p in range(32)])
    orb_1e = count_s6_orbits([((p, -1),) for p in range(32)])
    orb_2f = count_s6_orbits([tuple(sorted(((p1, 1), (p2, 1)))) for p1, p2 in itertools.combinations(range(32), 2)])
    orb_2e = count_s6_orbits([tuple(sorted(((p1, -1), (p2, -1)))) for p1, p2 in itertools.combinations(range(32), 2)])
    orb_1f1e = count_s6_orbits([tuple(sorted(((p1, 1), (p2, -1)))) for p1 in range(32) for p2 in range(32) if p1 != p2])
    require(
        (orb_1f, orb_1e, orb_2f, orb_2e, orb_1f1e) == (4, 4, 12, 12, 20),
        f"Unexpected S_6 defect orbit breakdown: {(orb_1f, orb_1e, orb_2f, orb_2e, orb_1f1e)}",
    )

    ordered_pair_orbits: dict[tuple[int, int, int], tuple[int, int]] = {}
    unordered_pair_orbits: set[tuple[tuple[int, int, int], tuple[int, int, int]]] = set()
    for p1 in range(32):
        for p2 in range(32):
            if p1 == p2:
                continue
            orb_k = canon_pair_orbit(p1, p2)
            if orb_k not in ordered_pair_orbits:
                ordered_pair_orbits[orb_k] = (p1, p2)
            unordered_pair_orbits.add(canon_unordered_two_orbit(p1, p2))
    require(len(ordered_pair_orbits) == 20 and len(unordered_pair_orbits) == 12, "Expected 20 ordered / 12 unordered 2-pair orbits")

    defect_patterns: list[tuple[str, tuple[str, object], list[tuple[int, int]]]] = []
    for p1_rep in (0, 1, 3, 7):
        defect_patterns.append((f"1_full_{p1_rep}", ("1f", p1_rep), [(p1_rep, +1)]))
        defect_patterns.append((f"1_empty_{p1_rep}", ("1e", p1_rep), [(p1_rep, -1)]))
    for orb_k, (p1, p2) in sorted(ordered_pair_orbits.items()):
        u_orb = canon_unordered_two_orbit(p1, p2)
        defect_patterns.append((f"2_full_{orb_k}", ("2f", u_orb), [(p1, +1), (p2, +1)]))
        defect_patterns.append((f"2_empty_{orb_k}", ("2e", u_orb), [(p1, -1), (p2, -1)]))
        defect_patterns.append((f"1_full_1_empty_{orb_k}", ("1f1e", orb_k), [(p1, +1), (p2, -1)]))
    require(len(defect_patterns) == 68, "Expected 68 ordered defect configurations")
    require(len({u_key for _, u_key, _ in defect_patterns}) == 52, "Expected 52 distinct unordered defect orbits")

    mask_cols = {b: [i for i in range(6) if (b >> i) & 1] for b in masks4}
    proj_pair = {
        b: [min(project_mask_bits(p, mask_cols[b]), 15 ^ project_mask_bits(p, mask_cols[b])) for p in range(32)]
        for b in masks4
    }

    ux_poly: Counter[tuple[tuple[int, ...], tuple[int, ...]]] = Counter()
    for a, b, d in itertools.product(range(16), repeat=3):
        g = parity_sign((a & b) | d) - parity_sign((a | b) & d)
        if g == 0:
            continue
        items = [(min(idx, 15 ^ idx), -1 if idx >= 8 else 1) for idx in (a, b, d)]
        for mask3 in range(8):
            u_idx: list[int] = []
            x_idx: list[int] = []
            coef = g
            for slot in range(3):
                rep, sgn = items[slot]
                if (mask3 >> slot) & 1:
                    x_idx.append(rep)
                    coef *= sgn
                else:
                    u_idx.append(rep)
            ux_poly[(tuple(sorted(u_idx)), tuple(sorted(x_idx)))] += coef

    u_cache_ord: dict[tuple[int, ...], set[tuple[int, int, int, int]]] = {}
    u_raw_counts: dict[tuple[int, ...], int] = {}
    w_vecs_4 = [[parity_sign((1 << j) & i) for i in range(8)] for j in range(4)]

    def get_w4_ord(u_vec: tuple[int, ...]) -> tuple[int, set[tuple[int, int, int, int]]]:
        if u_vec not in u_cache_ord:
            raw_poly: Counter[tuple[int, ...]] = Counter()
            for (u_idx, x_idx), coef in ux_poly.items():
                if coef == 0:
                    continue
                val = coef
                for u_i in u_idx:
                    val *= u_vec[u_i]
                raw_poly[x_idx] += val
            ranges = [tuple(range(-min(u, 8 - u), min(u, 8 - u) + 1, 2)) for u in u_vec]

            # Build outer-in-(x0..x4) / inner-in-(x5..x7) compiled Horner evaluator for u_vec
            outer_g: dict[tuple[int, ...], dict[tuple[int, ...], int]] = defaultdict(dict)
            for x_idx, val in raw_poly.items():
                if val == 0:
                    continue
                hi_k = tuple(v for v in x_idx if v >= 5)
                lo_k = tuple(v for v in x_idx if v < 5)
                outer_g[hi_k][lo_k] = val

            def _horner_x(td: dict[tuple[int, ...], int], start: int, end: int) -> str:
                if not td:
                    return "0"
                if start == end:
                    return str(td.get((), 0))
                by_p: dict[int, dict[tuple[int, ...], int]] = {}
                for mk, cv in td.items():
                    pc = mk.count(start)
                    by_p.setdefault(pc, {})[tuple(v for v in mk if v != start)] = cv
                pts = []
                for pc in sorted(by_p):
                    sub = _horner_x(by_p[pc], start + 1, end)
                    if sub == "0":
                        continue
                    if pc == 0:
                        pts.append(sub)
                    elif pc == 1:
                        pts.append(f"x{start}*({sub})")
                    else:
                        pts.append(f"(x{start}**{pc})*({sub})")
                return "(" + " + ".join(pts) + ")" if pts else "0"

            # Split inner polynomial by powers of x7 (0, 1, 2, 3) -> base + x7*(k1 + x7*(k2 + x7*c777))
            c0_hi: dict[tuple[int, ...], int] = defaultdict(dict)  # type: ignore[assignment]
            x7_groups: list[dict[tuple[int, ...], dict[tuple[int, ...], int]]] = [defaultdict(dict), defaultdict(dict), defaultdict(dict), defaultdict(dict)]
            for hi_k, lo_d in outer_g.items():
                p7 = hi_k.count(7)
                k56 = tuple(v for v in hi_k if v != 7)
                x7_groups[p7][k56] = lo_d

            pre_lines = []
            coeff_exprs = []
            g_id = 0
            for p7 in range(4):
                terms_p7 = []
                for k56, lo_d in sorted(x7_groups[p7].items()):
                    hx = _horner_x(lo_d, 0, 5)
                    if hx == "0":
                        continue
                    if not k56:
                        vname = f"b_{p7}_{g_id}"
                        g_id += 1
                        pre_lines.append(f"                        {vname} = {hx}")
                        terms_p7.append(vname)
                    else:
                        vname = f"g_{p7}_{g_id}"
                        g_id += 1
                        pre_lines.append(f"                        {vname} = {hx}")
                        mul = "*".join(f"x{v}" for v in k56)
                        terms_p7.append(f"{vname}*{mul}")
                coeff_exprs.append(" + ".join(terms_p7) if terms_p7 else "0")

            pre_block = "\n".join(pre_lines) if pre_lines else "                        pass"
            b_expr, k1_expr, k2_expr, k3_expr = coeff_exprs
            src_u = f"""def _solve_u(r0, r1, r2, r3, r4, r5, r6, r7):
    raw_cnt = 0
    ord_sols = set()
    for x0 in r0:
        for x1 in r1:
            for x2 in r2:
                for x3 in r3:
                    for x4 in r4:
{pre_block}
                        a5_0 = x0 - x1 + x2 - x3 + x4
                        a5_1 = x0 + x1 - x2 - x3 + x4
                        a5_2 = x0 + x1 + x2 + x3 - x4
                        a5_3 = x0 + x1 + x2 + x3 + x4
                        for x5 in r5:
                            a6_0 = a5_0 - x5
                            a6_1 = a5_1 + x5
                            a6_2 = a5_2 - x5
                            a6_3 = a5_3 + x5
                            for x6 in r6:
                                bv = {b_expr}
                                k1v = {k1_expr}
                                k2v = {k2_expr}
                                k3v = {k3_expr}
                                a7_0 = a6_0 + x6
                                a7_1 = a6_1 - x6
                                a7_2 = a6_2 - x6
                                a7_3 = a6_3 + x6
                                for x7 in r7:
                                    if bv + x7 * (k1v + x7 * (k2v + x7 * k3v)) == 0:
                                        raw_cnt += 1
                                        ord_sols.add((a7_0 - x7, a7_1 - x7, a7_2 - x7, a7_3 + x7))
    return raw_cnt, ord_sols
"""
            ns_u: dict[str, object] = {}
            exec(compile(src_u, "<w4_u>", "exec"), ns_u)
            raw_cnt, ord_sols = ns_u["_solve_u"](*ranges)
            u_raw_counts[u_vec] = raw_cnt
            u_cache_ord[u_vec] = ord_sols
        return u_raw_counts[u_vec], u_cache_ord[u_vec]

    seen_1f1e: set[tuple[int, int]] = set()
    defect_empty_cnt = 0
    distinct_orbits_empty: set[tuple[str, object]] = set()
    for pname, u_key, defects in defect_patterns:
        face_sets: dict[int, set[tuple[int, int, int, int]]] = {}
        for b in masks4:
            u_vec = [4] * 8
            for p_idx, eps in defects:
                u_vec[proj_pair[b][p_idx]] += eps
            raw_cnt, ord_sols = get_w4_ord(tuple(u_vec))
            face_sets[b] = ord_sols
            if pname.startswith("1_full_1_empty_") and proj_pair[b][defects[0][0]] != proj_pair[b][defects[1][0]]:
                seen_1f1e.add((raw_cnt, len(ord_sols)))

        five_sets: dict[int, set[tuple[int, int, int, int, int]]] = {}
        for k in range(6):
            s_mask = 63 ^ (1 << k)
            s_cols = [i for i in range(6) if i != k]
            subs4 = [s_mask ^ (1 << i) for i in s_cols]
            by_tail: defaultdict[tuple[int, ...], set[int]] = defaultdict(set)
            for t in face_sets[subs4[1]]:
                by_tail[t[1:]].add(t[0])
            cand5: set[tuple[int, int, int, int, int]] = set()
            for t0 in face_sets[subs4[0]]:
                for val0 in by_tail.get(t0[1:], ()):
                    v5 = (val0,) + t0
                    if all((v5[:i_d] + v5[i_d + 1 :]) in face_sets[subs4[i_d]] for i_d in range(2, 5)):
                        cand5.add(v5)
            five_sets[k] = cand5

        by_pref4: defaultdict[tuple[int, ...], set[int]] = defaultdict(set)
        for t in five_sets[4]:
            by_pref4[t[:4]].add(t[4])
        cand6 = [
            t5 + (v5,)
            for t5 in five_sets[5]
            for v5 in by_pref4.get(t5[:4], ())
            if all((t5 + (v5,))[:k] + (t5 + (v5,))[k + 1 :] in five_sets[k] for k in range(4))
        ]
        require(len(cand6) == 0, f"Two-defect relational join non-empty for {pname}")
        defect_empty_cnt += 1
        distinct_orbits_empty.add(u_key)
    require(len(distinct_orbits_empty) == 52 and defect_empty_cnt == 68, "Two-defect 52/68 empty counts mismatch")

    require(
        seen_1f1e == {(258, 190), (176, 160), (174, 146), (308, 222), (188, 168), (224, 208), (214, 198), (528, 172)},
        "Two-defect 1-full-1-empty table mismatch",
    )

    # 4 unbalanced proper-even-free 2^16 B_6 searches (|F| in {16, 48})
    pow3_6 = [3 ** i for i in range(8)]
    base_tables: dict[int, list[int]] = {}
    for base_w in (1, 3):
        p_b: Counter[tuple[int, ...]] = Counter()
        for a, b, d in itertools.product(range(16), repeat=3):
            g = parity_sign((a & b) | d) - parity_sign((a | b) & d)
            if g == 0:
                continue
            terms = [(min(idx, 15 ^ idx), -1 if idx >= 8 else 1) for idx in (a, b, d)]
            for m3 in range(8):
                cf = g
                d_idx: list[int] = []
                for slot in range(3):
                    rep, sgn = terms[slot]
                    if (m3 >> slot) & 1:
                        d_idx.append(rep)
                        cf *= sgn
                    else:
                        cf *= base_w
                p_b[tuple(sorted(d_idx))] += cf
        c0 = p_b[()]
        lin_t = [(k[0], cf) for k, cf in p_b.items() if len(k) == 1 and cf]
        quad_t = [(k[0], k[1], cf) for k, cf in p_b.items() if len(k) == 2 and cf]
        cub_t = [(k[0], k[1], k[2], cf) for k, cf in p_b.items() if len(k) == 3 and cf]
        tbl_flat = [0] * (3 ** 8)
        for dvec in itertools.product((-1, 0, 1), repeat=8):
            val = c0 + sum(cf * dvec[i] for i, cf in lin_t) + sum(cf * dvec[i] * dvec[j] for i, j, cf in quad_t) + sum(cf * dvec[i] * dvec[j] * dvec[k] for i, j, k, cf in cub_t)
            idx3 = sum((dvec[i] + 1) * pow3_6[i] for i in range(8))
            tbl_flat[idx3] = abs(val)
        base_tables[base_w] = tbl_flat

    even_reps = [x for x in range(32) if x.bit_count() % 2 == 0]
    odd_reps = [x for x in range(32) if x.bit_count() % 2 == 1]
    unbal_mins: dict[str, int] = {}
    base_sum_2pow = 2 * sum(pow3_6)
    for label, reps, base_w in (
        ("even16", even_reps, 1),
        ("odd16", odd_reps, 1),
        ("even48_odd_full", even_reps, 3),
        ("odd48_even_full", odd_reps, 3),
    ):
        tbl_flat = base_tables[base_w]
        lo_tables: list[list[int]] = []
        hi_tables: list[list[int]] = []
        for b in masks4:
            cols = mask_cols[b]
            u_map: list[tuple[int, int]] = []
            for r in reps:
                px = project_mask_bits(r, cols)
                u_map.append((px, 1) if px < 8 else (15 ^ px, -1))
            lo_t = [base_sum_2pow + sum((1 if ((lo >> i) & 1) else -1) * u_map[i][1] * pow3_6[u_map[i][0]] for i in range(8)) for lo in range(256)]
            hi_t = [sum((1 if ((hi >> (i - 8)) & 1) else -1) * u_map[i][1] * pow3_6[u_map[i][0]] for i in range(8, 16)) for hi in range(256)]
            lo_tables.append(lo_t)
            hi_tables.append(hi_t)

        best = 10 ** 18
        best_bits = 0
        for hi in range(256):
            h_vals = [ht[hi] for ht in hi_tables]
            base_b = hi << 8
            for lo in range(256):
                cur_max = 0
                for lt, hv in zip(lo_tables, h_vals):
                    v = tbl_flat[(lt[lo] + hv) >> 1]
                    if v > cur_max:
                        cur_max = v
                        if cur_max >= best:
                            break
                else:
                    best = cur_max
                    best_bits = base_b | lo

        f_best = [0] * 64
        for idx, r in enumerate(reps):
            f_best[r if ((best_bits >> idx) & 1) else (r ^ 63)] = 1
        if base_w == 3:
            other = odd_reps if reps is even_reps else even_reps
            for r in other:
                f_best[r] = 1
                f_best[r ^ 63] = 1
        _, gh_best = lattice_imbalance(f_best, 6)
        require(max(abs(gh_best[b]) for b in masks4) == best, f"Unbalanced B6 verify mismatch {label}")
        unbal_mins[label] = best
        checks += 65536

    require(
        unbal_mins == {"even16": 32, "odd16": 128, "even48_odd_full": 1408, "odd48_even_full": 1408},
        f"Unbalanced B6 mins mismatch: {unbal_mins}",
    )
    checks += defect_empty_cnt

    return {
        "b6_poly_monomials": len(lin) + len(cub),
        "b6_poly_gcd": 8,
        "b6_cutoff_table": cutoff_table,
        "b6_recon_counts": cnt,
        "b6_recon_all_69_d6_hist": {str(k): v for k, v in sorted(all_recon_d6.items())},
        "b6_recon_spectrum": {f"{k[0]},{k[1]}": v for k, v in sorted(out_surv.items())},
        "b6_2_6_3_2_candidates_checked": comb_total,
        "b6_2_6_3_2_designs": len(designs),
        "b6_design_extremizers": len(extremizers),
        "b6_design_d6_gap": 576,
        "b6_design_distance": "15/32",
        "b6_384_one_pair_perts": pert_checked,
        "b6_one_pair_pert_counts": {str(k): v for k, v in sorted(pert_d6_counts.items())},
        "b6_continuous_zero_verified": True,
        "b6_two_defect_distinct_orbits_empty": len(distinct_orbits_empty),
        "b6_two_defect_ordered_configs_empty": defect_empty_cnt,
        "b6_unbalanced_proper_even_free_mins": unbal_mins,
    }, checks


def verify_resilient_gaps_and_graphs() -> tuple[dict[str, object], int]:
    checks = 0

    def c_func(u: tuple[int, ...]) -> int:
        s = sum(u)
        return s ** 3 - 4 * s * sum(v * v for v in u) + 4 * sum(v ** 3 for v in u)

    # 1. Thm 1.2(a) / Sec. 5.2 local patterns (5 sorted tuples)
    pats_12a = set()
    for k in range(1, 5):
        for v in itertools.product(range(-4, 5), repeat=k):
            if 0 in v:
                continue
            if sum(v) == 2 and sum(abs(x) for x in v) <= 4:
                pats_12a.add((tuple(sorted(v, reverse=True)), c_func(v)))
    require(
        pats_12a == {((2,), 8), ((1, 1), 0), ((3, -1), 32), ((2, 1, -1), -8), ((1, 1, 1, -1), -16)},
        "Thm 1.2(a) local patterns mismatch",
    )
    checks += 1

    # 2. Thm 1.2(b) / Sec. 5.3 local survivors (2 patterns)
    surv_12b = set()
    for k in range(1, 5):
        for l_val in range(-4, 5):
            if (l_val + 1) % 2 != 0:
                continue
            for v in itertools.product(range(-4, 5), repeat=k):
                if 0 in v or sum(v) != 1 or abs(l_val) + sum(abs(x) for x in v) > 4:
                    continue
                cv = c_func(v)
                if -24 * l_val + l_val * l_val - cv < -24:
                    surv_12b.add((l_val, tuple(sorted(v, reverse=True)), cv))
    require(surv_12b == {(3, (1,), 1), (1, (2, -1), 9)}, "Thm 1.2(b) survivors mismatch")
    checks += 1

    # 3. 98 local patterns verified across q = 4, 6, 8 against general Walsh contraction
    patterns_98: set[tuple[int, tuple[int, ...]]] = set()
    for k in range(0, 5):
        for l_val in range(-4, 5):
            for v in itertools.product(range(-4, 5), repeat=k):
                if 0 in v:
                    continue
                if abs(l_val) + sum(abs(x) for x in v) <= 4:
                    patterns_98.add((l_val, tuple(sorted(v))))
    require(len(patterns_98) == 98, f"Expected 98 local patterns, got {len(patterns_98)}")

    for q in (4, 6, 8):
        m_cap = 1 << q
        h_cap = 3 ** (q - 1) + 2
        c_n = 2 * m_cap
        beta = (1 << q) - 1
        c_vec = [0] * (1 << (q + 2))
        c_vec[0] = c_n
        for l_val, v in patterns_98:
            c_vec[beta] = (c_n * l_val) // 4
            for idx, vx in enumerate(v):
                c_vec[beta ^ (1 << idx)] = (c_n * vx) // 4
            got = general_walsh_contraction(c_vec, q + 2, beta)
            sv = sum(v)
            rhs = -(m_cap * ((16 * h_cap - 24 * l_val + l_val * l_val) * sv - c_func(v))) // 4
            require(got == rhs, f"Local 98-pattern mismatch q={q} l={l_val} v={v}: {got} vs {rhs}")
            for idx in range(len(v)):
                c_vec[beta ^ (1 << idx)] = 0
            c_vec[beta] = 0
            checks += 1

    # 4. Sec. 5.3 (Thm 1.2(b)) exhaustive 772 active even-degree graphs / 775 configs in 6-vertex ambient space
    nv_amb = 6
    edges_all = list(itertools.combinations(range(nv_amb), 2))
    edge_idx = {e: i for i, e in enumerate(edges_all)}
    triples_all = list(itertools.combinations(range(nv_amb), 3))
    t_edges = [
        (edge_idx[(t[0], t[1])], edge_idx[(t[0], t[2])], edge_idx[(t[1], t[2])])
        for t in triples_all
    ]

    distinct_graphs = 0
    graph_configs = 0
    graphs_by_nv: Counter[int] = Counter()
    configs_by_nv: Counter[int] = Counter()
    vertex_feas_evals = 0

    for nv in (3, 4, 5, 6):
        act_edges_pool = list(itertools.combinations(range(nv), 2))
        for emask_sub in range(1, 1 << len(act_edges_pool)):
            m_e = emask_sub.bit_count()
            if m_e < 3 or m_e > 12:
                continue
            deg = [0] * nv
            active_idx = []
            for ei_sub, (u, v) in enumerate(act_edges_pool):
                if (emask_sub >> ei_sub) & 1:
                    deg[u] += 1
                    deg[v] += 1
                    active_idx.append(edge_idx[(u, v)])
            if any(d == 0 or (d & 1) for d in deg):
                continue
            distinct_graphs += 1
            graphs_by_nv[nv] += 1
            l_configs = [tuple([1] * m_e)]
            if m_e == 3:
                for pos3 in range(3):
                    cfg = [1, 1, 1]
                    cfg[pos3] = 3
                    l_configs.append(tuple(cfg))

            for l_mags in l_configs:
                graph_configs += 1
                configs_by_nv[nv] += 1
                l_cost = sum(x * x for x in l_mags)
                rem_budget = 16 - l_cost
                l1_edges = {active_idx[k] for k, lm in enumerate(l_mags) if lm == 1}
                l3_edges = {active_idx[k] for k, lm in enumerate(l_mags) if lm == 3}
                cand_heavy = [ti for ti, te in enumerate(t_edges) if not (set(te) & l3_edges)]

                def solve_lights(h_assign: list[tuple[int, int]], b_h: int) -> bool:
                    nonlocal vertex_feas_evals
                    rem_b = rem_budget - b_h
                    heavy_cnt_e = [0] * len(edges_all)
                    heavy_sum_e = [0] * len(edges_all)
                    for ti, xv in h_assign:
                        for ei in t_edges[ti]:
                            heavy_cnt_e[ei] += 1
                            heavy_sum_e[ei] += xv
                    for ei in l1_edges:
                        if heavy_cnt_e[ei] != 1:
                            return False
                    active_need: dict[int, tuple[int, int | None]] = {}
                    for k_i, ei in enumerate(active_idx):
                        if l_mags[k_i] == 3:
                            if heavy_cnt_e[ei] != 0:
                                return False
                            active_need[ei] = (1, None)
                        else:
                            active_need[ei] = (1, -1 if heavy_sum_e[ei] > 0 else 1)
                    if rem_b < len(active_idx):
                        return False
                    cand_light = [
                        ti for ti, te in enumerate(t_edges)
                        if all(heavy_cnt_e[ei] == 0 or ei in l1_edges for ei in te)
                    ]
                    inact_edges = [ei for ei in range(len(edges_all)) if ei not in active_need]

                    def bt_light(l_used: int, cur_l: list[tuple[int, int]]) -> bool:
                        nonlocal vertex_feas_evals
                        l_cnt_e = [0] * len(edges_all)
                        l_sum_e = [0] * len(edges_all)
                        for ti, lv in cur_l:
                            for ei in t_edges[ti]:
                                l_cnt_e[ei] += 1
                                l_sum_e[ei] += lv
                        first_unsat = None
                        for ei, (req_c, req_sgn) in active_need.items():
                            if l_cnt_e[ei] > req_c:
                                return False
                            if l_cnt_e[ei] == req_c and req_sgn is not None and l_sum_e[ei] != req_sgn:
                                return False
                            if l_cnt_e[ei] < req_c and first_unsat is None:
                                first_unsat = ei
                        for ei in inact_edges:
                            if l_cnt_e[ei] == 0 and (heavy_sum_e[ei] + l_sum_e[ei]) != 0:
                                return False
                        if first_unsat is None:
                            for ei in inact_edges:
                                if (heavy_sum_e[ei] + l_sum_e[ei]) != 0:
                                    first_unsat = ei
                                    break
                        if first_unsat is None:
                            vertex_feas_evals += 1
                            avail_b = rem_b - l_used
                            full_x = {ti: xv for ti, xv in h_assign}
                            for ti, lv in cur_l:
                                full_x[ti] = lv
                            v_x = [sum(xv for ti, xv in full_x.items() if v_i in triples_all[ti]) for v_i in range(nv_amb)]
                            for signs_l in itertools.product((-1, 1), repeat=m_e):
                                v_base = [
                                    (sum(l_mags[ik] * signs_l[ik] for ik, ei in enumerate(active_idx) if v_i in edges_all[ei]) + v_x[v_i]) % 4
                                    for v_i in range(nv_amb)
                                ]

                                def can_fix(idx_e: int, rem_c: int, cur_v: list[int]) -> bool:
                                    base_need = sum(1 if (r & 1) else (4 if r == 2 else 0) for r in cur_v)
                                    if base_need <= rem_c:
                                        return True
                                    if idx_e == len(inact_edges) or rem_c <= 0:
                                        return False
                                    if (sum(1 for r in cur_v if r & 1) + 1) // 2 > rem_c:
                                        return False
                                    ei = inact_edges[idx_e]
                                    u_e, v_e = edges_all[ei]
                                    if cur_v[u_e] != 0 or cur_v[v_e] != 0:
                                        for lv in (1, -1):
                                            nv_c = list(cur_v)
                                            nv_c[u_e] = (nv_c[u_e] + lv) % 4
                                            nv_c[v_e] = (nv_c[v_e] + lv) % 4
                                            if can_fix(idx_e + 1, rem_c - 1, nv_c):
                                                return True
                                        if rem_c >= 4 and (cur_v[u_e] == 2 or cur_v[v_e] == 2):
                                            nv_c = list(cur_v)
                                            nv_c[u_e] = (nv_c[u_e] + 2) % 4
                                            nv_c[v_e] = (nv_c[v_e] + 2) % 4
                                            if can_fix(idx_e + 1, rem_c - 4, nv_c):
                                                return True
                                    return can_fix(idx_e + 1, rem_c, cur_v)

                                if can_fix(0, avail_b, v_base):
                                    return True
                            return False
                        if l_used == rem_b:
                            return False
                        used_t = {ti for ti, _ in h_assign} | {ti for ti, _ in cur_l}
                        for ti in cand_light:
                            if ti in used_t or first_unsat not in t_edges[ti]:
                                continue
                            for lv in (-1, 1):
                                if first_unsat in active_need:
                                    req_s = active_need[first_unsat][1]
                                    if req_s is not None and lv != req_s:
                                        continue
                                if bt_light(l_used + 1, cur_l + [(ti, lv)]):
                                    return True
                        return False

                    return bt_light(0, [])

                def bt_heavy(h_list: list[tuple[int, int]], uncovered: set[int]) -> bool:
                    b_h = 4 * len(h_list)
                    if not uncovered and solve_lights(h_list, b_h):
                        return True
                    if b_h + 4 > rem_budget:
                        return False
                    target_e = min(uncovered) if uncovered else None
                    used_h = {ti for ti, _ in h_list}
                    min_next = (h_list[-1][0] + 1) if (not uncovered and h_list) else 0
                    for ti in cand_heavy:
                        if ti in used_h:
                            continue
                        te = t_edges[ti]
                        if target_e is not None:
                            if target_e not in te or any(ei in l1_edges and ei not in uncovered for ei in te):
                                continue
                        elif ti < min_next:
                            continue
                        new_unc = uncovered - set(te)
                        for xv in (-2, 2):
                            if bt_heavy(h_list + [(ti, xv)], new_unc):
                                return True
                    return False

                require(not bt_heavy([], set(l1_edges)), f"Sec. 5.3 counterexample on nv={nv}")
                checks += 1

    require(
        distinct_graphs == 772
        and graph_configs == 775
        and dict(sorted(graphs_by_nv.items())) == {3: 1, 4: 3, 5: 38, 6: 730}
        and dict(sorted(configs_by_nv.items())) == {3: 4, 4: 3, 5: 38, 6: 730},
        f"Unexpected graph/config counts: {distinct_graphs}/{graph_configs}",
    )
    require(vertex_feas_evals > 0, "Vertex feasibility check was never exercised")

    # Explicit regression witness: nv=6 K_3 configuration (cost 14 <= 16) rejected by vertex mod-4 constraint (17 > 16)
    x_k3_wit = {
        (0, 1, 2): -2,
        (0, 1, 3): 1,
        (0, 2, 4): 1,
        (1, 2, 5): 1,
        (3, 4, 5): 1,
        (0, 3, 4): -1,
        (1, 3, 5): -1,
        (2, 4, 5): -1,
    }
    d_wit: Counter[tuple[int, int]] = Counter()
    v_wit: Counter[int] = Counter()
    for (a_w, b_w, c_w), val_w in x_k3_wit.items():
        for pair_w in ((a_w, b_w), (a_w, c_w), (b_w, c_w)):
            d_wit[pair_w] += val_w
        for vw in (a_w, b_w, c_w):
            v_wit[vw] += val_w
    require({e: d for e, d in d_wit.items() if d != 0} == {(0, 1): -1, (0, 2): -1, (1, 2): -1}, "K_3 witness edges mismatch")
    cost_k3_wit = 3 + sum(val_w * val_w for val_w in x_k3_wit.values())
    require(cost_k3_wit == 14, "K_3 witness base cost != 14")
    min_b_k3 = min(
        sum(min((-(lv + v_wit[idx_w])) % 4, 4 - ((-(lv + v_wit[idx_w])) % 4)) ** 2
            for idx_w, lv in enumerate((sg[0] + sg[1], sg[0] + sg[2], sg[1] + sg[2])))
        for sg in itertools.product((-1, 1), repeat=3)
    )
    require(min_b_k3 == 3 and cost_k3_wit + min_b_k3 == 17 > 16, "K_3 witness vertex rejection mismatch")
    checks += 1

    # 5. Sharp resilient witnesses for Thm 1.2(a) & Thm 1.2(b) across n = 6, 8, 10, 12
    resilient_witnesses: dict[str, dict[str, int]] = {}
    for n in (6, 8, 10, 12):
        q = n - 2
        m_pow = 1 << q
        delta_res = m_pow * (8 * (3 ** (q - 1)) + 14)
        delta_bal = m_pow * (4 * (3 ** (q - 1)) + 2)
        full_m = (1 << n) - 1
        w_q_masks = [m for m in range(1 << n) if m.bit_count() == q]

        # Thm 1.2(a) witness: h = Maj(z1, z2, z3)
        f_12a = [
            (1 + parity_sign(x & full_m) * (1 if (parity_sign(x & 1) + parity_sign(x & 2) + parity_sign(x & 4)) > 0 else -1)) // 2
            for x in range(1 << n)
        ]
        _, gh_12a = lattice_imbalance(f_12a, n)
        d_12a = max(abs(gh_12a[b]) for b in w_q_masks)
        require(d_12a == delta_res, f"Thm 1.2(a) sharp mismatch n={n}")

        # Distance-1/2 witness: h = Maj(z123, z145, z246)
        f_dh = [
            (1 + parity_sign(x & full_m) * (1 if (parity_sign(x & 0b000111) + parity_sign(x & 0b011001) + parity_sign(x & 0b101010)) > 0 else -1)) // 2
            for x in range(1 << n)
        ]
        c_dh = fwht(f_dh)
        require(all(c_dh[m] == 0 for m in range(1 << n) if m.bit_count() == n - 1), f"Maj3 not distance 1/2 n={n}")
        _, gh_dh = lattice_imbalance(f_dh, n)
        d_dh = max(abs(gh_dh[b]) for b in w_q_masks)
        require(d_dh == delta_res, f"Maj3 distance-1/2 sharp mismatch n={n}")

        # Thm 1.2(b) sharp witness: h = -1 + 2 * 1_{z1=z2=z3=1}
        f_12b = [(1 + parity_sign(x & full_m) * (1 if (x & 7) == 0 else -1)) // 2 for x in range(1 << n)]
        _, gh_12b = lattice_imbalance(f_12b, n)
        d_12b = max(abs(gh_12b[b]) for b in w_q_masks)
        require(d_12b == delta_bal, f"Thm 1.2(b) sharp mismatch n={n}")

        resilient_witnesses[str(n)] = {"delta_res": d_12a, "delta_res_dist_half": d_dh, "delta_bal": d_12b}
        checks += 3

    return {
        "thm12a_local_patterns": len(pats_12a),
        "thm12b_survivors": len(surv_12b),
        "local_patterns_q468_count": len(patterns_98),
        "distinct_active_even_graphs": distinct_graphs,
        "active_even_graph_configs_checked": graph_configs,
        "step3_vertex_feas_evals": vertex_feas_evals,
        "step3_k3_ambient_witness_rejected": True,
        "resilient_sharp_witnesses_n6_to_n12": resilient_witnesses,
    }, checks


def run_checks() -> dict[str, object]:
    b345_res, c1 = verify_b3_b4_b5_exhaustive()
    b6_res, c2 = verify_b6_sharp_stability()
    res_gaps, c3 = verify_resilient_gaps_and_graphs()
    return {
        "b3_b4_b5_exhaustive": b345_res,
        "b6_sharp_stability": b6_res,
        "checks_executed": c1 + c2 + c3,
        "pass": True,
        "resilient_gaps_and_graphs": res_gaps,
    }


def main() -> int:
    if sys.flags.optimize or not __debug__:
        sys.stderr.write("ERROR: Run without Python -O optimization.\n")
        return 2
    res = run_checks()
    print(f"stability_cert.py: PASS ({res['checks_executed']} checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
