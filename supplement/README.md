# Anonymous Computational Supplement

Pure standard-library Python (`>= 3.10`) verification suite for the paper
*Parity Rigidity from Cubic Meet--Join Statistics on the Boolean Cube*.

## Requirements

- Python `3.10` or newer (standard library only; no external packages).
- Invoke without `-O` (`python -B`); `verify.py` and all submodules reject `-O` / `not __debug__` with exit code `2` and use fail-closed runtime `require(...)` checks (zero `assert` statements).

## Commands

```bash
# Primary read-only check against canonical report.json and SHA256SUMS:
python -B verify.py --check-report

# Optional standalone module checks:
python -B contraction.py
python -B four_face_cert.py
python -B stability_cert.py
```

To regenerate `report.json` and `SHA256SUMS` intentionally, work on a separate copy and run:

```bash
python -B verify.py --write-report
```

On Python `3.14`, the full suite runs `1,403,604` check units across the three verification modules (`checks_executed` counts deterministic assertion, exhaustive-enumeration, and algebraic evaluation units).

## Archive Contents (7 Files)

1. `README.md`: Technical documentation, manuscript mapping, check counts, and usage.
2. `verify.py`: Unified verification orchestrator (`--check-report` read-only default; `--write-report` regeneration) enforcing canonical byte-exact `SHA256SUMS`.
3. `contraction.py`: Coupling, noise-stability kernel vs `W_1`, Walsh contractions, commutators, separations, conservative `Decimal` FKN obstruction bounds, and `B_14` witness (`88,184` checks).
4. `four_face_cert.py`: Centered 4-face normal form, dynamic `B_5`/`B_6` elimination, `Prop. 6.4` closure (`n = 5..9`), Boolean-realizable local `q = 4` scans (`M_loc in {1, 2, 4, ..., 1024}`), and integer-box MITM (`q = 4` for `n = 5..10`, `q = 6` for `n = 8, 9`) (`397,778` checks).
5. `stability_cert.py`: Exhaustive `B_3..B_5`, sharp `B_6` design stability (`576`, `69` direct checks / `26` with `D_6 <= 608`, `384` perturbations, `52` distinct `S_6`-orbits / `68` ordered defect configs, `4 x 65,536` unbalanced searches), and `Sec. 5` resilient gaps (`772` distinct graphs / `775` configs) (`917,642` checks).
6. `report.json`: Deterministic serialized output of `verify.py --write-report` (`schema = parity_rigidity_supplement.v1`).
7. `SHA256SUMS`: Canonical sorted LF-only SHA-256 manifest for the 6 companion files.

## Manuscript Mapping

### Section 2 (`contraction.py`)
- `Theorem 2.1`: Ordered coupling `N <= Z <= M`, median decomposition, and exhaustive `4,096`-triple Hamming slack on `B_4`.
- Exhaustive `65,536` subsets of `B_4`: `G_F == 0 <=> |F| <= 1` (`17` subsets), first-moment `W_1`, sharp cardinality moment maxima, single-bit projection formula, non-circular noise-kernel `Stab'_0` vs `W_1` (`gf` & pair distance, `61/64` on sample), and odd-mask `w = 3` witnesses (`+128` on `B_4`, `+8192` on `B_6`).
- `Theorem 2.2`, `Lemma 2.3`, `Corollary 2.4`, `Proposition 2.5`: Single-bit factors, general Walsh contraction, Mobius-dual contraction `(9)` on `B_4, B_6, B_8`, and single-character closed form (`Prop. 2.5`, `6,288` checks on `n = 2, 4, 6, 8` plus even `n = 10` full mask).

### Section 3 (`contraction.py`, `stability_cert.py`)
- `Theorem 3.1`: Arbitrary-`F` weight-2 formula (`393,216` checks on `B_4`) and sharp weight-2 `l_2` bound (`52` signed dictator checks across `B_5..B_8`, `8` on `B_4`).
- `Theorem 3.2` & `Theorem 3.3`: Equal-degree `(n - 1)` separation `F_{+,n}, F_{-,n}` for even `n = 4, 6, 8, 10` (`-152, -3680, -125312, -4482560`), mixed non-SA non-SS families (`n = 4, 6, 8`), and complete `12,870`-set `B_4` balanced classification (`222 = 8 + 70 + 144`).

### Sections 4-5 (`contraction.py`, `stability_cert.py`)
- `Section 4` (`Lemmas 4.1-4.4`, `Theorem 1.1`): Inclusion/down commutator `D_{k+1} U_k - U_{k-1} D_k = (n - 2k) I` (`n = 4..9`, `1 <= k <= n - 1`) and norm bounds through `n = 200`.
- `Lemma 5.1`: Realizable-projection `l_1` simplex inequality `|T_beta| >= (K + 1)|s|` across grid tuples for `q = 2, 4, 6`, `r = 1, 2` (tight at `(3/4, -1/4, 0, ...)`).
- `Theorem 1.2(a)-(b)` (`Sections 5.2-5.3`): `98` local patterns (`q = 4, 6, 8`), **`772`** distinct active even-degree graphs (`775` edge-magnitude configs) searched in 6-vertex ambient space with inactive edges and mod-4 vertex restoration (`vertex_feas_evals > 0`, explicit `nv = 6` `K_3` witness rejection), and sharp witnesses for `n = 6, 8, 10, 12`.

### Section 6 (`four_face_cert.py`, `stability_cert.py`)
- `Proposition 6.1` (`Section 6.1`): Centered 4-face normal form across all `3^8 = 6,561` (`385` zeros) and `5^8 = 390,625` (`3,481` zeros, `86` sorted quadruples, `gcd = 8`, `+8` lifted `B_6` witness).
- `Theorem 6.2` & `Theorem 6.3`: Dynamic `Section 6.1` corner-bound + gcd elimination on `B_5` (`2 -> 1`, `3` patterns) and `B_6` (`28` positive-`H` candidates -> `5` solvable rows including `L = 0` at `((-2,0,2,2),1)`, no 3-term AP(4) in `{0, +-16, +-20, +-32}`, sole mod-4 survivor `((-2,1,1,2), 1, 0, 0, -1)`).
- `Proposition 6.4`: Energy-overlap closure (`n = 5..9`): `|V_4| = 16, 86, 885, 13821, 280527`, surviving counts `1, 4, 3, 1, 3`, and lone-singleton `P_{n,4}(t,t,t,t) != 0` refutations (`n = 7, 9`).
- Exhaustive `B_3` (`16` self-dual: `2` solutions, gap `32`), `B_4` (`256` self-dual: `8` solutions, gap `152`), and `B_5` (`65,536` self-dual: `2` on `|beta| = 4`, gap `32`; `222` on `|beta| = 2`, gap `632`).

### Section 7 (`stability_cert.py`, `contraction.py`)
- `Section 7.1` (`Proposition 7.1`): Exact gaps on `B_4` (`152`) and `B_5` (`32` exhaustive on `|beta| = 4`; `632` on `|beta| = 2`).
- `Section 7.2` (`Theorem 1.4`): Sharp `B_6` cutoffs (`E in {0, 48, 88, 96, 104, 568, 576, 608}`), aligned-triple `E <= 96` check (`t = (-8,-8,-8,-8)` gives `7360 > 96`), direct `32^3` subset triple summation on all `69` reconstructions (filtering the `26` with `D_6 <= 608` yields `(0,32):12, (576,2):12, (608,16):2`), exhaustive `C(20, 10) = 184,756` search (`12` `2-(6,3,2)` designs -> `24` extremizers at `D_6 = 576`, distance `15/32`), and `384` one-pair perturbations (`{768: 120, 2176: 264}`).
- `Section 7.3`: Two-defect rigidity across **`52`** distinct unordered `S_6`-orbits (`68` ordered defect configurations, all empty), `4 x 65,536` unbalanced proper-even-free `B_6` searches (`32, 128, 1408, 1408`), and continuous exact-zero `B_6` witness.
- `Section 7.4` (`Theorem 1.5`): FKN-type obstruction (`L = 4, 8, 12, 16, 20`) verified on centered `f_L = 2 F_L - 1` using conservative `Decimal` (`prec = 80`, `ROUND_CEILING`/`ROUND_FLOOR`) arithmetic (`log10(sum E_beta^2) < -9` at `L = 16`, `< -24` at `L = 20`), plus an auxiliary single-block `n = 8, L = 4, m = 1` check confirming exact distance `1/2` to all weight-7 parities (whereas `Theorem 1.5` at `L = 4` has `n = 148`).

### Section 8 & Appendix A (`four_face_cert.py`, `contraction.py`, `Proposition A.1`)
- Exhaustive `B_6` `33^4 = 1,185,921` integer-box scan (`3,169` roots, minimums `17/16`, `143`, `3/2`) and exact `q = 4` integer-box MITM for `n = 5..10` (`0` off-`e_1` roots for `n <= 8`; `2` classes at `n = 9`; `6` classes at `n = 10`).
- `q = 6, n = 9` off-`e_1` root `x = (250, -114, -134, 198, -58, -138)` and `q = 6, n = 8` (`M = 64`) analytic (`412 > 384`) + MITM (`0` off-`e_1` roots) checks.
- `Proposition 8.1`: Boolean-realizable `q = 4` local Hadamard scan over `M_loc in {1, 2, 4, ..., 1024}` (`p + u + v <= M_loc + h` domain, explicit boundary witness `y = (513, -170, -170, -171)`, `0` off-`e_1` classes for `n <= 13`, `4` at `n = 14`), `n = 10` nonzero lower-singleton `-448,992` lift matching `Section 6` parameters `(0, -32, -32, -18, 32, 13, -18, -29)` and `P_{10,4}((296, 20, -104, -204)) = 0`, and full `16,384`-point `B_{14}` root `x = (2504, -224, -288, -1976)` with all `14` global singletons equal to `0`.
