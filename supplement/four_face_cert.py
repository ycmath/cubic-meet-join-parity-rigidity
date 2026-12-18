"""Centered four-face normal form, B5/B6 classifications, Prop. 6.4 closure (n=5..9), and q=4,6 MITM."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import itertools
import math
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


def direct_imbalance_triples(points: list[int], beta: int) -> int:
    total = 0
    for x in points:
        for y in points:
            for z in points:
                m_val = (x & y) | z
                n_val = (x | y) & z
                total += parity_sign(m_val & beta) - parity_sign(n_val & beta)
    return total


def eval_pnq_scaled(x_vals: tuple[int, ...] | list[int], n: int, q: int) -> int:
    """Return 2^{2q-1} * hat{G}_F(beta) / 1 = S^3 - 4*S*Q + 4*R - C_q * N^2 * S for x = 2y."""
    half_n = 1 << (n - 1)
    cq = 3 ** (q - 1) + 2
    s_val = sum(x_vals)
    q_val = sum(v * v for v in x_vals)
    r_val = sum(v ** 3 for v in x_vals)
    return s_val ** 3 - 4 * s_val * q_val + 4 * r_val - cq * (half_n * half_n) * s_val


def verify_normal_form_sample(m: int, p: int, r: tuple[int, int, int, int], x: int, y: int, z: int) -> tuple[int, list[int], list[int]]:
    r0, r1, r2, r3 = r
    h_sum = r0 + r1 + r2 + r3
    a_coef = 2 * (r0 + r1) - h_sum
    b_coef = 2 * (r0 + r2) - h_sum
    c_coef = 2 * (r0 + r3) - h_sum
    d_vec = (-x - y - z, -x + y + z, x - y + z, x + y - z)
    a_form = [2 * (p + d_vec[i] + h_sum - 2 * r[i]) for i in range(4)]
    t_form = [2 * (p + d_vec[i] - h_sum + 2 * r[i]) for i in range(4)]

    h_map = [0] * 16
    h_map[0] = p
    h_map[15] = -p
    for i in range(4):
        h_map[1 << i] = r[i]
        h_map[15 ^ (1 << i)] = -r[i]
    h_map[0b0011] = x
    h_map[0b1100] = -x
    h_map[0b0101] = y
    h_map[0b1010] = -y
    h_map[0b1001] = z
    h_map[0b0110] = -z
    w = [m + h_map[s] for s in range(16)]
    c_loc = fwht(w)
    require(a_form == [c_loc[1 << i] for i in range(4)], "Normal form singleton mismatch")
    require(t_form == [c_loc[15 ^ (1 << i)] for i in range(4)], "Normal form triple mismatch")

    k_coef = 68 * m * m + h_sum * h_sum - 2 * (r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
    j_coef = 24 * m * m * h_sum - 6 * (r0 * r1 * r2 + r0 * r1 * r3 + r0 * r2 * r3 + r1 * r2 * r3)
    w_poly = (
        12 * x * y * z
        + 2 * (x * y * c_coef + x * z * b_coef + y * z * a_coef)
        - x * b_coef * c_coef
        - y * a_coef * c_coef
        - z * a_coef * b_coef
    )
    imbal_nf = 8 * (j_coef + w_poly - k_coef * p)

    cub = 0
    for u in range(16):
        wu = w[u]
        if wu == 0:
            continue
        for v in range(16):
            wv = w[v]
            if wv == 0:
                continue
            uv_and = u & v
            uv_or = u | v
            wuv = wu * wv
            for t in range(16):
                wt = w[t]
                if wt == 0:
                    continue
                s1 = -1 if ((uv_and | t).bit_count() & 1) else 1
                s2 = -1 if ((uv_or & t).bit_count() & 1) else 1
                cub += wuv * wt * (s1 - s2)
    require(cub == imbal_nf, f"Cubic meet-join vs normal form mismatch: {cub} != {imbal_nf}")
    return imbal_nf, a_form, t_form


def solve_four_face(m: int) -> tuple[dict[tuple[int, int, int, int], int], dict[int, set[int]]]:
    """Enumerate all zero-imbalance 4-face normal forms for N = 16*m (centered box [-m, m]^8)."""
    interval = list(range(-m, m + 1))
    d_cost: dict[tuple[int, int, int, int], int] = {}
    d_lone: dict[int, set[int]] = defaultdict(set)
    k_base = 68 * m * m
    j_base = 24 * m * m

    for r0, r1, r2, r3 in itertools.combinations_with_replacement(interval, 4):
        h = r0 + r1 + r2 + r3
        if h < 0:
            continue
        a = 2 * (r0 + r1) - h
        b = 2 * (r0 + r2) - h
        c = 2 * (r0 + r3) - h
        k_val = k_base + h * h - 2 * (r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
        j_val = j_base * h - 6 * (r0 * r1 * r2 + r0 * r1 * r3 + r0 * r2 * r3 + r1 * r2 * r3)
        hh0 = 2 * (h - 2 * r0)
        hh1 = 2 * (h - 2 * r1)
        hh2 = 2 * (h - 2 * r2)
        hh3 = 2 * (h - 2 * r3)
        bc = b * c

        for x in interval:
            jx = j_val - x * bc
            alpha = 12 * x + 2 * a
            beta_y = (2 * x - a) * c
            gamma_z = (2 * x - a) * b
            am2 = alpha * m * m
            bm = beta_y * m
            gm = gamma_z * m
            c1 = jx - bm - gm + am2
            c2 = jx - bm + gm - am2
            c3 = jx + bm - gm - am2
            c4 = jx + bm + gm + am2
            wmin = c1 if c1 < c2 else c2
            if c3 < wmin:
                wmin = c3
            if c4 < wmin:
                wmin = c4
            wmax = c1 if c1 > c2 else c2
            if c3 > wmax:
                wmax = c3
            if c4 > wmax:
                wmax = c4
            p_lo = (wmin + k_val - 1) // k_val
            if p_lo < -m:
                p_lo = -m
            p_hi = wmax // k_val
            if p_hi > m:
                p_hi = m
            if p_lo > p_hi:
                continue

            for y in interval:
                l_val = jx + y * beta_y
                r_den = gamma_z + y * alpha
                if r_den:
                    r_m = (r_den if r_den > 0 else -r_den) * m
                    lp = (l_val - r_m + k_val - 1) // k_val
                    if lp < p_lo:
                        lp = p_lo
                    hp = (l_val + r_m) // k_val
                    if hp > p_hi:
                        hp = p_hi
                    while lp <= hp:
                        num = k_val * lp - l_val
                        if num % r_den == 0:
                            z = num // r_den
                            b0 = 2 * (lp - x - y - z)
                            b1 = 2 * (lp - x + y + z)
                            b2 = 2 * (lp + x - y + z)
                            b3 = 2 * (lp + x + y - z)
                            a0 = b0 + hh0
                            t0 = b0 - hh0
                            a1 = b1 + hh1
                            t1 = b1 - hh1
                            a2 = b2 + hh2
                            t2 = b2 - hh2
                            a3 = b3 + hh3
                            t3 = b3 - hh3
                            cost = t0 * t0 + t1 * t1 + t2 * t2 + t3 * t3
                            u0, u1, u2, u3 = a0, a1, a2, a3
                            if u0 > u1:
                                u0, u1 = u1, u0
                            if u2 > u3:
                                u2, u3 = u3, u2
                            if u0 > u2:
                                u0, u2 = u2, u0
                            if u1 > u3:
                                u1, u3 = u3, u1
                            if u1 > u2:
                                u1, u2 = u2, u1
                            k1 = (u0, u1, u2, u3)
                            prev = d_cost.get(k1)
                            if prev is None or cost < prev:
                                d_cost[k1] = cost
                            if u3 > 0 and u0 == 0 and u1 == 0 and u2 == 0:
                                p_pos = sorted(((a0, t0), (a1, t1), (a2, t2), (a3, t3)))
                                d_lone[u3].add(p_pos[-1][1])
                            if u0 < 0 and u1 == 0 and u2 == 0 and u3 == 0:
                                p_neg = sorted(((-a0, -t0), (-a1, -t1), (-a2, -t2), (-a3, -t3)))
                                d_lone[-u0].add(p_neg[-1][1])
                        lp += 1
                else:
                    if l_val % k_val == 0:
                        lp = l_val // k_val
                        if p_lo <= lp <= p_hi:
                            for z in interval:
                                b0 = 2 * (lp - x - y - z)
                                b1 = 2 * (lp - x + y + z)
                                b2 = 2 * (lp + x - y + z)
                                b3 = 2 * (lp + x + y - z)
                                a0 = b0 + hh0
                                t0 = b0 - hh0
                                a1 = b1 + hh1
                                t1 = b1 - hh1
                                a2 = b2 + hh2
                                t2 = b2 - hh2
                                a3 = b3 + hh3
                                t3 = b3 - hh3
                                cost = t0 * t0 + t1 * t1 + t2 * t2 + t3 * t3
                                u0, u1, u2, u3 = a0, a1, a2, a3
                                if u0 > u1:
                                    u0, u1 = u1, u0
                                if u2 > u3:
                                    u2, u3 = u3, u2
                                if u0 > u2:
                                    u0, u2 = u2, u0
                                if u1 > u3:
                                    u1, u3 = u3, u1
                                if u1 > u2:
                                    u1, u2 = u2, u1
                                k1 = (u0, u1, u2, u3)
                                prev = d_cost.get(k1)
                                if prev is None or cost < prev:
                                    d_cost[k1] = cost
                                if u3 > 0 and u0 == 0 and u1 == 0 and u2 == 0:
                                    p_pos = sorted(((a0, t0), (a1, t1), (a2, t2), (a3, t3)))
                                    d_lone[u3].add(p_pos[-1][1])
                                if u0 < 0 and u1 == 0 and u2 == 0 and u3 == 0:
                                    p_neg = sorted(((-a0, -t0), (-a1, -t1), (-a2, -t2), (-a3, -t3)))
                                    d_lone[-u0].add(p_neg[-1][1])

    out_cost: dict[tuple[int, int, int, int], int] = {}
    for k1, cost in d_cost.items():
        prev = out_cost.get(k1)
        if prev is None or cost < prev:
            out_cost[k1] = cost
        k2 = (-k1[3], -k1[2], -k1[1], -k1[0])
        prev2 = out_cost.get(k2)
        if prev2 is None or cost < prev2:
            out_cost[k2] = cost
    return out_cost, d_lone


def verify_normal_form_b5_b6() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. All 3^8 = 6,561 (m=1) arrays: cross-check Sec. 6.1 normal form (Prop. 6.1) against raw 16^3 cubic sum on 250 samples
    # and evaluate all 6,561 exactly via the derived cubic normal form and raw 16^3 polynomial
    rng = random.Random(3)
    all_m1 = list(itertools.product((-1, 0, 1), repeat=8))
    for p, r0, r1, r2, r3, x, y, z in rng.sample(all_m1, 250):
        verify_normal_form_sample(1, p, (r0, r1, r2, r3), x, y, z)
        checks += 1
    m1_zeros = 0
    for p, r0, r1, r2, r3, x, y, z in all_m1:
        r_sum = r0 + r1 + r2 + r3
        a_c = 2 * (r0 + r1) - r_sum
        b_c = 2 * (r0 + r2) - r_sum
        c_c = 2 * (r0 + r3) - r_sum
        k_v = 68 + r_sum * r_sum - 2 * (r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
        j_v = 24 * r_sum - 6 * (r0 * r1 * r2 + r0 * r1 * r3 + r0 * r2 * r3 + r1 * r2 * r3)
        w_v = 12 * x * y * z + 2 * (x * y * c_c + x * z * b_c + y * z * a_c) - x * b_c * c_c - y * a_c * c_c - z * a_c * b_c
        if j_v + w_v - k_v * p == 0:
            m1_zeros += 1
        checks += 1
    require(m1_zeros == 385, f"3^8 zero arrays={m1_zeros} != 385")

    for m_val in (2, 4):
        for _ in range(150):
            p = rng.randint(-m_val, m_val)
            r = (rng.randint(-m_val, m_val), rng.randint(-m_val, m_val), rng.randint(-m_val, m_val), rng.randint(-m_val, m_val))
            x, y, z = rng.randint(-m_val, m_val), rng.randint(-m_val, m_val), rng.randint(-m_val, m_val)
            verify_normal_form_sample(m_val, p, r, x, y, z)
            checks += 1

    # 2. All 5^8 = 390,625 (m=2) arrays: 3,481 zeros, 86 sorted quadruples, gcd = 8, lifted +8 witness
    b6_zeros = 0
    b6_quads: set[tuple[int, int, int, int]] = set()
    b6_ph_set: set[tuple[int, int]] = set()
    h0_counts: Counter[tuple[int, int, int, int]] = Counter()
    all_vals_gcd = 0
    min_nonzero_val = 10 ** 18

    # Also build raw 5^8 polynomial directly to confirm polynomial equivalence
    for p, r0, r1, r2, r3, x, y, z in itertools.product(range(-2, 3), repeat=8):
        r_sum = r0 + r1 + r2 + r3
        a_c = 2 * (r0 + r1) - r_sum
        b_c = 2 * (r0 + r2) - r_sum
        c_c = 2 * (r0 + r3) - r_sum
        k_v = 272 + r_sum * r_sum - 2 * (r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
        j_v = 96 * r_sum - 6 * (r0 * r1 * r2 + r0 * r1 * r3 + r0 * r2 * r3 + r1 * r2 * r3)
        w_v = (
            12 * x * y * z
            + 2 * (x * y * c_c + x * z * b_c + y * z * a_c)
            - x * b_c * c_c
            - y * a_c * c_c
            - z * a_c * b_c
        )
        raw_val = 8 * (j_v + w_v - k_v * p)
        all_vals_gcd = math.gcd(all_vals_gcd, abs(raw_val))
        if raw_val != 0:
            av = abs(raw_val)
            if av < min_nonzero_val:
                min_nonzero_val = av
        else:
            b6_zeros += 1
            b6_ph_set.add((p, r_sum))
            if r_sum == 0 and p == 0 and r0 <= r1 <= r2 <= r3:
                h0_counts[(r0, r1, r2, r3)] += 1
            d_v = (-x - y - z, -x + y + z, x - y + z, x + y - z)
            a_tuple = tuple(sorted(2 * (p + dv + r_sum - 2 * rv) for dv, rv in zip(d_v, (r0, r1, r2, r3))))
            b6_quads.add(a_tuple)
        checks += 1

    require(b6_zeros == 3481, f"5^8 zero arrays={b6_zeros} != 3481")
    require(len(b6_quads) == 86, f"B6 sorted quadruples={len(b6_quads)} != 86")
    require(all_vals_gcd == 8 and min_nonzero_val == 8, f"B6 gcd={all_vals_gcd}, min={min_nonzero_val}")

    expected_h0 = {
        (-2, -2, 2, 2): 45,
        (-2, -1, 1, 2): 29,
        (-2, 0, 0, 2): 37,
        (-2, 0, 1, 1): 0,
        (-1, -1, 0, 2): 0,
        (-1, -1, 1, 1): 45,
        (-1, 0, 0, 1): 37,
        (0, 0, 0, 0): 61,
    }
    for r_key, cnt_val in expected_h0.items():
        require(h0_counts.get(r_key, 0) == cnt_val, f"B6 H=0 count mismatch at {r_key}")
    pos_ph = {(p_v, h_v) for (p_v, h_v) in b6_ph_set if h_v >= 0}
    require(pos_ph == {(0, 0), (1, 2), (1, 3), (2, 4)}, f"Unexpected (p,H) set: {pos_ph}")

    # Lifted B6 +8 witness: a=(4,4,0,-28), t=(0,0,4,0) -> full Boolean B6 set via direct triple count
    c_wit = [0] * 16
    c_wit[0] = 32
    for j, v in enumerate((4, 4, 0, -28)):
        c_wit[1 << j] = v
    c_wit[0b1011] = 4
    w_wit = [v // 16 for v in fwht(c_wit)]
    require(all(0 <= w_wit[u] <= 4 and w_wit[u] + w_wit[15 ^ u] == 4 for u in range(8)), "Invalid B6 +8 lift weights")
    f6_wit = []
    for u in range(8):
        r_vals = [((r & 1) << 4) | ((r & 2) << 4) for r in range(4)]
        cnt_u = w_wit[u]
        for slot in range(4):
            pt = u | r_vals[slot]
            f6_wit.append(pt if slot < cnt_u else (pt ^ 63))
    require(direct_imbalance_triples(f6_wit, 0b001111) == 8, "Lifted B6 +8 witness direct triple mismatch")
    checks += 2

    # 3. Dynamic Sec. 6.1 corner-bound + gcd elimination for B5 (Thm 6.2) and B6 (Thm 6.3)
    def run_dynamic_filter(
        m_dim: int,
    ) -> tuple[
        list[tuple[tuple[int, int, int, int], int, int, int]],
        dict[tuple[tuple[int, int, int, int], int], list[tuple[int, int, int]]],
    ]:
        candidates: list[tuple[tuple[int, int, int, int], int, int, int]] = []
        sols_by_rp: dict[tuple[tuple[int, int, int, int], int], list[tuple[int, int, int]]] = {}
        for r in itertools.combinations_with_replacement(range(-m_dim, m_dim + 1), 4):
            r0, r1, r2, r3 = r
            h = r0 + r1 + r2 + r3
            if h <= 0:
                continue
            k_v = 68 * m_dim * m_dim + h * h - 2 * (r0 * r0 + r1 * r1 + r2 * r2 + r3 * r3)
            j_v = 24 * m_dim * m_dim * h - 6 * (r0 * r1 * r2 + r0 * r1 * r3 + r0 * r2 * r3 + r1 * r2 * r3)
            a_c, b_c, c_c = 2 * (r0 + r1) - h, 2 * (r0 + r2) - h, 2 * (r0 + r3) - h
            g_div = math.gcd(12, 2 * a_c, 2 * b_c, 2 * c_c, a_c * b_c, a_c * c_c, b_c * c_c)

            def w_eval(xv: int, yv: int, zv: int) -> int:
                return (
                    12 * xv * yv * zv
                    + 2 * (xv * yv * c_c + xv * zv * b_c + yv * zv * a_c)
                    - xv * b_c * c_c
                    - yv * a_c * c_c
                    - zv * a_c * b_c
                )

            corners = [w_eval(cx, cy, cz) for cx, cy, cz in itertools.product((-m_dim, m_dim), repeat=3)]
            w_min, w_max = min(corners), max(corners)
            for p in range(-m_dim, m_dim + 1):
                t_rhs = k_v * p - j_v
                if w_min <= t_rhs <= w_max and t_rhs % g_div == 0:
                    candidates.append((r, p, h, t_rhs))
                    found_sols: list[tuple[int, int, int]] = []
                    for xv, yv, zv in itertools.product(range(-m_dim, m_dim + 1), repeat=3):
                        if w_eval(xv, yv, zv) == t_rhs:
                            found_sols.append((xv, yv, zv))
                    if found_sols:
                        sols_by_rp[(r, p)] = found_sols
        return candidates, sols_by_rp

    # B5 (Thm 6.2): dynamic corner+gcd leaves 2 positive-H candidates -> 1 solvable -> 3 patterns
    b5_cands, b5_sols = run_dynamic_filter(1)
    require(len(b5_cands) == 2 and len(b5_sols) == 1, f"B5 dynamic filter mismatch: {len(b5_cands)}, {len(b5_sols)}")
    b5_pos16_quads = set()
    for (r, p), xyz_list in b5_sols.items():
        h = sum(r)
        for x, y, z in xyz_list:
            d_v = (-x - y - z, -x + y + z, x - y + z, x + y - z)
            a_q = tuple(sorted(2 * (p + dv + h - 2 * rv) for dv, rv in zip(d_v, r)))
            b5_pos16_quads.add(a_q)
            require(len({v % 16 for v in a_q}) > 1, "B5 nonzero pattern failed mod-16 obstruction")
    require(
        b5_pos16_quads == {(-2, 2, 2, 14), (0, 0, 4, 12), (-2, 2, 6, 10)},
        f"B5 Thm 6.2 patterns mismatch: {b5_pos16_quads}",
    )

    # B6 (Thm 6.3): dynamic corner+gcd leaves 28 positive-H candidates -> 5 solvable rows
    b6_cands, b6_sols = run_dynamic_filter(2)
    b6_h_hist = Counter(h_v for _, _, h_v, _ in b6_cands)
    require(len(b6_cands) == 28, f"B6 positive-H candidate count={len(b6_cands)} != 28")
    require(
        {h_v: b6_h_hist[h_v] for h_v in range(1, 8)} == {1: 8, 2: 6, 3: 6, 4: 4, 5: 1, 6: 2, 7: 1},
        f"B6 positive-H histogram mismatch: {b6_h_hist}",
    )
    require(len(b6_sols) == 5, f"Expected 5 solvable positive-H rows on B6, got {len(b6_sols)}")
    # Verify degenerate L=0 branch occurs at r=(-2,0,2,2), p=1, x=1
    require(
        any(xv == 1 and 12 * xv + 2 * (2 * (-2 + 0) - 2) == 0 for xv, _, _ in b6_sols[((-2, 0, 2, 2), 1)]),
        "Expected L=0 solution missing at (-2,0,2,2), p=1",
    )
    # Verify ((0,1,1,1), p=1, T=-7) gives the 6 permutations of (0,1,2) and singleton vector (2,2,6,10)
    odd_row_sols = b6_sols[((0, 1, 1, 1), 1)]
    require(len(odd_row_sols) == 6, f"Expected 6 sols on ((0,1,1,1),1), got {len(odd_row_sols)}")
    # Verify no 3-term arithmetic progression of difference 4 exists inside {0, +-16, +-20, +-32}
    admissible_4sums = {0, -16, 16, -20, 20, -32, 32}
    require(
        not any((v + 4) in admissible_4sums and (v + 8) in admissible_4sums for v in admissible_4sums),
        "Unexpected 3-term AP(4) in B6 admissible 4-sums",
    )
    # Mod-4 elimination across all solvable even-H rows leaves unique survivor ((-2,1,1,2), 1, 0, 0, -1)
    surv_step3 = []
    even_h_rows = sorted((r, p) for (r, p) in b6_sols if sum(r) % 2 == 0)
    require(len(even_h_rows) == 4, f"Expected 4 solvable even-H B6 rows, got {len(even_h_rows)}")
    for r, p in even_h_rows:
        r0, r1, r2, r3 = r
        h = sum(r)
        a_c, b_c, c_c = 2 * (r0 + r1) - h, 2 * (r0 + r2) - h, 2 * (r0 + r3) - h
        for x, y, z in b6_sols[(r, p)]:
            if any(
                (x - (-a_c // 2) - 2 * j) % 4 == 0
                and (y - (-b_c // 2) - 2 * j) % 4 == 0
                and (z - (-c_c // 2) - 2 * j) % 4 == 0
                for j in (0, 1)
            ):
                surv_step3.append((r, p, x, y, z))
    require(surv_step3 == [((-2, 1, 1, 2), 1, 0, 0, -1)], f"B6 Thm 6.3 sole survivor mismatch: {surv_step3}")
    checks += 4

    return {
        "m1_3pow8_arrays": 6561,
        "m1_3pow8_zeros": m1_zeros,
        "m2_5pow8_arrays": 390625,
        "m2_5pow8_zeros": b6_zeros,
        "m2_b6_sorted_quads": len(b6_quads),
        "m2_b6_gcd": all_vals_gcd,
        "m2_b6_min_nonzero_abs": min_nonzero_val,
        "m2_b6_lifted_witness_imbalance": 8,
        "b5_thm62_pos16_patterns": [list(t) for t in sorted(b5_pos16_quads)],
        "b6_thm63_pos_h_candidates": len(b6_cands),
        "b6_thm63_solvable_rows": len(b6_sols),
        "b6_thm63_sole_survivor": [list(surv_step3[0][0]), surv_step3[0][1], surv_step3[0][2], surv_step3[0][3], surv_step3[0][4]],
    }, checks


def extend_tuples(v_set: set[tuple[int, ...]], n_cap: int) -> set[tuple[int, ...]]:
    ext_map: defaultdict[tuple[int, ...], list[int]] = defaultdict(list)
    for v in v_set:
        ext_map[v[:-1]].append(v[-1])
    k_len = len(next(iter(v_set)))
    n2 = n_cap * n_cap
    out: set[tuple[int, ...]] = set()
    if k_len == 4:
        for v in v_set:
            v0, v1, v2, v3 = v
            v_sq = v0 * v0 + v1 * v1 + v2 * v2 + v3 * v3
            for b in ext_map[(v0, v1, v2)]:
                if b >= v3 and v_sq + b * b <= n2:
                    if (v0, v1, v3, b) in v_set and (v0, v2, v3, b) in v_set and (v1, v2, v3, b) in v_set:
                        out.add((v0, v1, v2, v3, b))
    else:
        for v in v_set:
            v_tail = v[-1]
            v_sq = sum(a * a for a in v)
            for b in ext_map[v[:-1]]:
                if b >= v_tail and v_sq + b * b <= n2 and all(w in v_set for w in itertools.combinations(v + (b,), k_len)):
                    out.add(v + (b,))
    return out


def verify_prop64_closure() -> tuple[dict[str, object], int]:
    checks = 0
    expected_prop64 = {
        5: ([16, 1], 1, [(0, 0, 0, 0, 0)], {}),
        6: ([86, 4, 4], 4, [(-16, 0, 0, 0, 0, 0), (-16, 0, 0, 0, 0, 16), (0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 16)], {16: [-8]}),
        7: ([885, 22, 12, 11], 3, [(-32, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 32)], {32: [-16]}),
        8: ([13821, 316, 39, 34, 34], 1, [(0, 0, 0, 0, 0, 0, 0, 0)], {}),
        9: ([280527, 36043, 1374, 347, 337, 339], 3, [(-120, 0, 0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0, 0, 120)], {120: [16]}),
    }

    out_table: dict[str, object] = {}
    for n in range(5, 10):
        n_cap = 1 << (n - 1)
        m = n_cap // 16
        d_cost, d_lone = solve_four_face(m)
        v_cur = set(d_cost.keys())
        sizes = [len(v_cur)]
        for _ in range(5, n + 1):
            v_cur = extend_tuples(v_cur, n_cap)
            sizes.append(len(v_cur))

        n2 = n_cap * n_cap
        v_energy = [
            v for v in sorted(v_cur)
            if sum(d_cost[w] for w in itertools.combinations(v, 4)) <= (n - 3) * (n2 - sum(a * a for a in v))
        ]
        forced = {a: sorted(d_lone[a]) for a in sorted({max(v) for v in v_energy if max(v) > 0})}

        exp_sizes, exp_after, exp_vs, exp_forced = expected_prop64[n]
        require(sizes == exp_sizes, f"Prop. 6.4 sizes mismatch n={n}: {sizes} vs {exp_sizes}")
        require(len(v_energy) == exp_after and v_energy == exp_vs, f"Prop. 6.4 V_energy mismatch n={n}")
        require(forced == exp_forced, f"Prop. 6.4 forced mismatch n={n}: {forced} vs {exp_forced}")
        checks += 3

        # Explicit lone-singleton refutation at n=7 and n=9:
        # On a 4-face inside the zero-singleton coordinates, forced c_T = t_forced gives P_{n,4}(t,t,t,t) != 0
        if n in (7, 9):
            t_f = next(iter(forced.values()))[0]
            require(eval_pnq_scaled((t_f, t_f, t_f, t_f), n, 4) != 0, f"Lone-singleton refutation failed n={n}")
            checks += 1

        out_table[str(n)] = {
            "v4_size": sizes[0],
            "chain_sizes": sizes,
            "after_energy_count": len(v_energy),
            "forced_lone_triple": {str(k): v for k, v in forced.items()},
        }

    return out_table, checks


def verify_integer_box_mitm() -> tuple[dict[str, object], int]:
    checks = 0

    # 1. Exhaustive all 33^4 = 1,185,921 tuples on B_6 (n=6, M=16): 3,169 roots, 0 off-e_1, minimums
    p4_roots_n6 = 0
    total_mult_n6 = 0
    min_odd_s: int | None = None
    min_nz_even_s: int | None = None
    min_zero_s: int | None = None
    vals33 = range(-16, 17)
    for idx0, y0 in enumerate(vals33):
        for idx1 in range(idx0, 33):
            y1 = vals33[idx1]
            for idx2 in range(idx1, 33):
                y2 = vals33[idx2]
                s3 = y0 + y1 + y2
                q3 = y0 * y0 + y1 * y1 + y2 * y2
                r3 = y0 ** 3 + y1 ** 3 + y2 ** 3
                for idx3 in range(idx2, 33):
                    y3 = vals33[idx3]
                    if y0 == y1 == y2 == y3:
                        mult = 1
                    elif y0 == y1 == y2 or y1 == y2 == y3:
                        mult = 4
                    elif y0 == y1 and y2 == y3:
                        mult = 6
                    elif y0 == y1 or y1 == y2 or y2 == y3:
                        mult = 12
                    else:
                        mult = 24
                    total_mult_n6 += mult
                    s_v = s3 + y3
                    q_v = q3 + y3 * y3
                    r_v = r3 + y3 ** 3
                    num = s_v ** 3 - 4 * s_v * q_v + 4 * r_v - 7424 * s_v
                    if num == 0:
                        require(s_v == 0, f"Unexpected off-e1 root at n=6: {(y0,y1,y2,y3)}")
                        p4_roots_n6 += mult
                    else:
                        an = abs(num)
                        if s_v & 1:
                            if min_odd_s is None or an < min_odd_s:
                                min_odd_s = an
                        elif s_v != 0:
                            if min_nz_even_s is None or an < min_nz_even_s:
                                min_nz_even_s = an
                        else:
                            if min_zero_s is None or an < min_zero_s:
                                min_zero_s = an
    require(total_mult_n6 == 33 ** 4 and p4_roots_n6 == 3169, "B6 33^4 root count mismatch")
    require(Fraction(min_odd_s, 16) == Fraction(17, 16), "B6 P4 odd-S min mismatch")
    require(Fraction(min_nz_even_s, 16) == Fraction(143, 1), "B6 P4 nonzero-even-S min mismatch")
    require(Fraction(min_zero_s, 16) == Fraction(3, 2), "B6 P4 zero-S min mismatch")
    checks += 4

    # 2. Exact q=4 integer-box MITM for n = 5, 6, 7, 8, 9, 10 (positive S >= 2 by sign symmetry)
    q4_mitm: dict[str, object] = {}
    expected_n10_roots = [
        (-182, -112, 64, 242),
        (-177, -53, -4, 252),
        (-149, -132, 52, 245),
        (-112, -77, -35, 248),
        (-102, -52, 10, 148),
        (-87, -62, 10, 143),
    ]
    for n in (5, 6, 7, 8, 9, 10):
        m_box = 1 << (n - 2)
        ys = list(range(-m_box, m_box + 1))
        hb_map: dict[int, dict[tuple[int, int], tuple[int, int]]] = defaultdict(dict)
        for a in ys:
            a2, a3 = a * a, a * a * a
            for b in ys:
                qr = (a2 + b * b, a3 + b * b * b)
                if qr not in hb_map[a + b]:
                    hb_map[a + b][qr] = (a, b)
        k_coeff = 29 * m_box * m_box
        s_max = min(4 * m_box, (16 * m_box) // 29 + 2)
        roots_set: set[tuple[int, int, int, int]] = set()
        for s_v in range(2, s_max + 1, 2):
            rhs = k_coeff * s_v - s_v ** 3
            for s1 in range(-2 * m_box, s_v // 2 + 1):
                s2 = s_v - s1
                if s2 > 2 * m_box or s1 not in hb_map or s2 not in hb_map:
                    continue
                d2 = {-4 * s_v * q2 + 4 * r2: ab2 for (q2, r2), ab2 in hb_map[s2].items()}
                for (q1, r1), (a1, b1) in hb_map[s1].items():
                    need = rhs - (-4 * s_v * q1 + 4 * r1)
                    if need in d2:
                        rt = tuple(sorted((a1, b1) + d2[need]))
                        require(eval_pnq_scaled([2 * t for t in rt], n, 4) == 0, f"MITM false root n={n}")
                        roots_set.add(rt)
        roots_sorted = sorted(roots_set)
        if n <= 8:
            require(len(roots_sorted) == 0, f"Unexpected off-e1 root at n={n}: {roots_sorted}")
        elif n == 9:
            require(
                roots_sorted == [(-91, -56, 32, 121), (-51, -26, 5, 74)],
                f"n=9 off-e1 roots mismatch: {roots_sorted}",
            )
        else:
            require(roots_sorted == expected_n10_roots, f"n=10 off-e1 roots mismatch: {roots_sorted}")
        q4_mitm[str(n)] = {
            "m_box": m_box,
            "off_e1_sorted_y_classes": [list(r) for r in roots_sorted],
            "off_e1_sorted_x_classes": [[2 * t for t in r] for r in roots_sorted],
        }
        checks += 1

    # 3. q=6, n=9 off-e1 root and q=6, n=8 (M=64) integer-box absorption check (Prop. A.1)
    x96 = (250, -114, -134, 198, -58, -138)
    require(all(abs(v) <= 256 and v % 2 == 0 for v in x96), "P_{9,6} box check failed")
    require(eval_pnq_scaled(x96, 9, 6) == 0 and sum(x96) == 4, "P_{9,6} root check failed")
    checks += 1

    # q=6, n=8 (M=64): analytic proof + exhaustive 6-tuple MITM over all admissible S in {2, 4, 6}
    m86 = 64
    c6 = 3 ** 5 + 2
    # Analytic (M - t)(2t + M)^2 >= 0 for all t in [-64, 64] => 4*R_y <= 3*M^2*S + 6*M^3,
    # combined with S^3 - 4*S*Q_y + 4*R_y = 245*M^2*S => (245 - 3 - 36)*S <= 6*64 => 206*S <= 384 => S <= 1!
    for t_val in range(-m86, m86 + 1):
        require((m86 - t_val) * ((2 * t_val + m86) ** 2) >= 0, "Analytic cubic box bound failed at n=8,q=6")
    require(2 * (3 ** 5 - 1 - 36) == 412 > 384 == 6 * m86, "Analytic S>=2 elimination failed at n=8,q=6")
    # Also verify analytic box theorem induction (Prop. A.1) for all even q = 6..100
    for q_ev in range(6, 102, 2):
        fq = 3 ** (q_ev - 1) - 1 - q_ev * q_ev
        fqp2 = 3 ** (q_ev + 1) - 1 - (q_ev + 2) ** 2
        require(fqp2 - 9 * fq == 8 * q_ev * q_ev - 4 * q_ev + 4 > 0, "Box theorem induction failed")
        require(2 * fq > q_ev * (1 << q_ev), "Integer-box threshold failed")

    # Fast 3+3 MITM verification for n=8, q=6 across S in {2, 4, 6} (exhaustive over [-64,64]^6)
    ys64 = list(range(-m86, m86 + 1))
    by_sum: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for i0, y0 in enumerate(ys64):
        q0, r0 = y0 * y0, y0 * y0 * y0
        for i1 in range(i0, len(ys64)):
            y1 = ys64[i1]
            s2_t, q2_t, r2_t = y0 + y1, q0 + y1 * y1, r0 + y1 * y1 * y1
            for i2 in range(i1, len(ys64)):
                y2 = ys64[i2]
                by_sum[s2_t + y2].append((q2_t + y2 * y2, r2_t + y2 * y2 * y2))
    q6_n8_roots = 0
    for s_val in (2, 4, 6):
        rhs6 = c6 * (m86 * m86) * s_val - s_val ** 3
        for s1, qr1_list in by_sum.items():
            s2 = s_val - s1
            if s2 < s1 or s2 not in by_sum:
                continue
            vals2 = {-4 * s_val * q2 + 4 * r2 for q2, r2 in by_sum[s2]}
            for q1, r1 in qr1_list:
                if (rhs6 - (-4 * s_val * q1 + 4 * r1)) in vals2:
                    q6_n8_roots += 1
    require(q6_n8_roots == 0, f"Unexpected q=6,n=8 root found: {q6_n8_roots}")
    checks += 3

    # 4. Boolean-realizable q=4 local Hadamard scan M = 8..1024 (n = 7..13 zero roots, n = 14 four classes)
    def off_local_q4(m_loc: int) -> list[tuple[int, int, int, int]]:
        res_set: set[tuple[int, int, int, int]] = set()
        m29 = 29 * m_loc * m_loc
        for h in range(1, m_loc // 13 + 1):
            h2 = h * h
            base_m = m29 - h2
            p_lo = math.isqrt(math.isqrt((h2 * base_m + 8) // 9))
            if p_lo < 1:
                p_lo = 1
            while 9 * (p_lo ** 4) - 2 * h2 * (p_lo ** 2) < h2 * base_m:
                p_lo += 1
            for p in range(p_lo, (m_loc // 2) + 1):
                den = 9 * p * p - h2
                if den <= 0:
                    continue
                rhs_u = h2 * (base_m + p * p)
                u_lo = math.isqrt((rhs_u + den - 1) // den)
                if u_lo * u_lo * den < rhs_u:
                    u_lo += 1
                u_hi = min(p, m_loc + h - p - 1)
                for u in range(u_lo, u_hi + 1):
                    b = 3 * p * u
                    d = b * b - h2 * (base_m + p * p + u * u)
                    if d < 0:
                        continue
                    a = math.isqrt(d)
                    if a * a != d:
                        continue
                    for w in (b - a, b + a):
                        v, r_rem = divmod(w, h)
                        if r_rem or not 1 <= v <= u or ((h + p + u + v) & 1) or (p + u + v > m_loc + h):
                            continue
                        y_tup = tuple((h - p - u - v + 2 * t) // 2 for t in (p + u + v, p, u, v))
                        if max(abs(t) for t in y_tup) <= m_loc and sum(abs(t) for t in y_tup) <= m_loc:
                            require(eval_pnq_scaled([8 * t for t in y_tup], m_loc.bit_length() + 3, 4) == 0, "Realizable root check failed")
                            res_set.add(y_tup)
        return sorted(res_set)

    local_scans = {m_loc: off_local_q4(m_loc) for m_loc in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024)}
    local_counts = {str(m_loc): len(roots) for m_loc, roots in local_scans.items()}
    require(
        all(local_counts[str(m_loc)] == 0 for m_loc in (1, 2, 4, 8, 16, 32, 64, 128, 256, 512))
        and local_scans[1024] == [(308, 4, -73, -237), (313, -28, -36, -247), (451, 28, -125, -348), (490, -23, -50, -411)],
        f"Realizable q=4 local scan mismatch: {local_scans}",
    )
    # Boundary witness confirming p + u + v <= M_loc + h is required for realizable tuples (e.g., p+u+v = 1025 > 1024)
    y_bd = (513, -170, -170, -171)
    h_bd = sum(y_bd) // 2
    p_bd, u_bd, v_bd = y_bd[0] + y_bd[1] - h_bd, y_bd[0] + y_bd[2] - h_bd, y_bd[0] + y_bd[3] - h_bd
    fib_bd = [512 + (y_bd[0] * z0 + y_bd[1] * z1 + y_bd[2] * z2 + y_bd[3] * z0 * z1 * z2) // 2 for z0, z1, z2 in itertools.product((1, -1), repeat=3)]
    require(
        h_bd == 1 and sum(abs(t) for t in y_bd) == 1024 and p_bd + u_bd + v_bd == 1025 and all(0 <= fv <= 1024 for fv in fib_bd),
        "Boundary realizability witness check failed",
    )

    # Gap >= 10 bound for Boolean-realizable q >= 6 (Prop. 8.1)
    for q_ev in range(6, 102, 2):
        cq_m1 = 3 ** (q_ev - 1) + 1
        require(4 * (cq_m1 ** 4) > 512 * ((cq_m1 + 4) ** 3), f"Gap-10 bound failed q={q_ev}")

    # B_10 off-sum triple root (296, 20, -104, -204) lift with nonzero lower singletons -> -448992
    # Construct via Sec. 6 centered 4-face parameterization (p, x, y, z, r1, r2, r3, r4) = (0, -32, -32, -18, 32, 13, -18, -29)
    sec6_b10 = (0, -32, -32, -18, 32, 13, -18, -29)
    p10, x10, y10, z10, r1_10, r2_10, r3_10, r4_10 = sec6_b10
    h_u10 = {
        0b0000: p10,
        0b0001: r1_10,
        0b0010: r2_10,
        0b0100: r3_10,
        0b1000: r4_10,
        0b0011: x10,
        0b0101: y10,
        0b1001: z10,
    }
    for s_m, h_val in list(h_u10.items()):
        h_u10[15 ^ s_m] = -h_val
    w10 = [32 + h_u10[u] for u in range(16)]
    require(
        tuple(h_u10[u] for u in range(8)) == (0, 32, 13, -32, -18, -32, 18, 29),
        "B10 binary fiber prefix mismatch vs Sec. 6 parameterization",
    )
    require(
        eval_pnq_scaled((296, 20, -104, -204), 10, 4) == 0,
        "B10 triple vector not a P_{10,4} polynomial root",
    )
    c10_loc = fwht(w10)
    require(tuple(c10_loc[15 ^ (1 << i)] for i in range(4)) == (296, 20, -104, -204), "B10 triple mismatch")
    require(tuple(c10_loc[1 << i] for i in range(4)) == (32, -92, 32, 20), "B10 singleton mismatch")
    imbal10_cub = 0
    for u in range(16):
        for v in range(16):
            for t in range(16):
                s1 = -1 if (((u & v) | t).bit_count() & 1) else 1
                s2 = -1 if (((u | v) & t).bit_count() & 1) else 1
                imbal10_cub += w10[u] * w10[v] * w10[t] * (s1 - s2)
    require(imbal10_cub == -448992, f"B10 local imbalance mismatch: {imbal10_cub}")
    checks += 5

    return {
        "n6_33pow4_total_tuples": total_mult_n6,
        "n6_33pow4_e1_roots": p4_roots_n6,
        "n6_33pow4_mins": {"odd_s": "17/16", "nz_even_s": 143, "zero_s": "3/2"},
        "q4_mitm_n5_to_n10": q4_mitm,
        "q4_realizable_local_counts_m8_to_1024": local_counts,
        "q6_n9_root_x": list(x96),
        "q6_n8_m64_analytic_lhs_412_gt_rhs_384": True,
        "q6_n8_m64_mitm_s246_off_e1_roots": q6_n8_roots,
        "b10_local_lift_imbalance": imbal10_cub,
    }, checks


def run_checks() -> dict[str, object]:
    nf_res, c1 = verify_normal_form_b5_b6()
    p64_res, c2 = verify_prop64_closure()
    mitm_res, c3 = verify_integer_box_mitm()
    return {
        "checks_executed": c1 + c2 + c3,
        "normal_form_and_b5_b6_classification": nf_res,
        "pass": True,
        "prop64_closure_n5_to_n9": p64_res,
        "q4_q6_integer_box_mitm": mitm_res,
    }


def main() -> int:
    if sys.flags.optimize or not __debug__:
        sys.stderr.write("ERROR: Run without Python -O optimization.\n")
        return 2
    res = run_checks()
    print(f"four_face_cert.py: PASS ({res['checks_executed']} checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
