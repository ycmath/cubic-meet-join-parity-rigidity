# Parity Rigidity from Cubic Meet--Join Statistics on the Boolean Cube

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25383891.svg)](https://doi.org/10.5281/zenodo.25383891)
[![DOI v0.9.0](https://zenodo.org/badge/DOI/10.5281/zenodo.25383892.svg)](https://doi.org/10.5281/zenodo.25383892)
[![alphaXiv AI Track](https://img.shields.io/badge/alphaXiv-AI%20Track-0b7285)](https://www.alphaxiv.org/abs/2612.parity-rigidity-meet-join-statistics)
[![HAL](https://img.shields.io/badge/HAL-hal--05916003v1-1c4f8a)](https://hal.science/hal-05916003)

**Release:** `v0.9.0` (Open-Access AI-Assisted Preprint Edition, `2026-12-18`)  
**Human Author (Seed & Steering):** Won Chul Yang (Independent Researcher; ORCID [`0009-0004-6447-2688`](https://orcid.org/0009-0004-6447-2688))  
**2020 Mathematics Subject Classification:** `06E30, 94D10, 42C10, 05B05`  
**Repository:** [`https://github.com/ycmath/cubic-meet-join-parity-rigidity`](https://github.com/ycmath/cubic-meet-join-parity-rigidity)

---

## Authorship, Steering, and AI Provenance

This preprint and its accompanying verification suite are released openly as an honest, AI-attributed mathematical work for independent verification and reuse by both human mathematicians and automated research agents:

- **Human Author (`Won Chul Yang`):** Originated the cubic meet--join parity imbalance inverse problem (conceptual seed), set the research direction, theorem objectives, and audit constraints (steering), and assumes public responsibility for releasing the manuscript and companion artifact.
- **AI Agent Workflows (OpenAI GPT and Google Gemini model families):** Conducted general-dimensional analytic proof exploration and development, counterexample and extremizer searches, implementation of the zero-dependency pure-Python verification suite (`1,403,604` deterministic check units), two rounds of multi-seat adversarial mathematical and software cross-auditing, and LaTeX typesetting.
- **Open Verification Invitation:** Every theorem is given with a self-contained argument, and all finite classifications, stability thresholds, and explicit witnesses are checked deterministically by `supplement/verify.py`. Human researchers and AI agents are invited to verify every proof and script directly and build on the results freely.

---

## Repository Layout

- `paper/Parity_Rigidity_Cubic_Meet_Join_v0_9_0.pdf`: Typeset preprint (`28` pages).
- `paper/Parity_Rigidity_Cubic_Meet_Join_v0_9_0.tex`: Self-contained standalone LaTeX source.
- `supplement/`: Pure standard-library Python (`>= 3.10`) verification suite (`README.md`, `verify.py`, `contraction.py`, `four_face_cert.py`, `stability_cert.py`, `report.json`, `SHA256SUMS`).
- `CITATION.cff` & `LICENSE`: Citation metadata (`MIT`) for archival indexing.

---

## Main Results (`v0.9.0`)

| Result | Scope & Hypotheses | Summary Statement |
|---|---|---|
| **Theorem 1.1** | All $n \ge 3$, self-dual $F : \{0,1\}^n \to \{0,1\}$ | $\widehat{G}_F(\beta) = 0$ on all even $2 \le |\beta| < d_*$ ($d_* = n-1$ even, $n$ odd) $\iff$ $F \in \mathcal{I}_n$ ($2n$ even / $2$ odd weight-$d_*$ signed parity indicators); proved analytically via Möbius-dual contraction and inclusion/down commutator absorption. Truncated version from even $q_0$ when odd layers $< q_0 - 1$ vanish. |
| **Theorem 3.1** | All $n \ge 3$, arbitrary / self-dual | Weight-$2$ vanishing forces $c_{\{i\}} = 0$, with sharp $\ell_2$ lower bound attained tight by signed dictators. |
| **Theorem 1.2(a)--(b)** | Single highest proper even layer $q = 2\lfloor(n-1)/2\rfloor$ | Self-dual + $\max(0,q-3)$-resilience recovers $\mathcal{I}_n$ for all $n \ge 3$; for even $n \ge 6$, sharp gaps $\Delta_n = 2^{n-2}(8\cdot 3^{n-3}+14)$ (self-dual, with $\min_{I\in\mathcal{I}_n}\mathbb{E}[(F-I)^2] \le D_n(F)/(2\Delta_n)$) and $\Delta_n^{\mathrm{bal}} = 2^{n-2}(4\cdot 3^{n-3}+2)$ (arbitrary balanced $(n-4)$-resilient, separating the zero-odd-spectrum class). |
| **Theorem 1.3** | Unconditional low dimensions ($3 \le n \le 9$) | Single top even layer suffices unconditionally for $n \in \{3,4,5,6\}$; weights $\{4,6\}$ at $n=7,8$ and $\{4,6,8\}$ at $n=9$ via energy-overlap singleton closure. |
| **Theorem 1.4** | Sharp quantitative stability ($n \le 6$) | Sharp gaps $\Delta_3 = 32$, $\Delta_4 = 152$, $\Delta_5 = 32$, and on $B_6$: $D_6(F) < 576 \iff F \in \mathcal{I}_6$ with sharp bound $\min_{I\in\mathcal{I}_6}\mathbb{E}[(F-I)^2] \le \frac{5}{6144} D_6(F)$, exactly $24$ extremizers from the $12$ simple $2$-$(6,3,2)$ designs ($D_6 = 576$, distance $15/32$), and empty two-defect closure across all $52$ nonempty $S_6$-orbits ($68$ ordered configs). |
| **Theorem 1.5** | Approximate lower-layer obstruction | Explicit $L$-block family $F_L$ whose centered sign function $f_L = 2F_L - 1$ has low-degree Fourier mass $\le 4m 2^{1-L} \to 0$ and vanishing normalized $q$-layer error while staying at distance $1/2$ from $\mathcal{I}_n$. |
| **Propositions 8.1 & A.1** | Absorption phase transition | At $q=4$, unrestricted integer-box absorption holds for $n \le 8$ and first fails at $n=9$; balanced Boolean-realizable local $q=4$ absorption persists through $n=13$ and first fails at $n=14$ ($n-q=10$, all global & local $4$-mask singletons zero). |

---

## Quick Verification (`1,403,604` Checks, Zero Dependencies)

Requires Python `3.10` or newer (standard library only). Execution under `-O` (`not __debug__`) is rejected with exit code `2` so runtime `require(...)` checks are never bypassed.

```bash
python -B supplement/verify.py --check-report
```

See [supplement/README.md](supplement/README.md) for section-by-section coverage across `contraction.py` (`88,184` checks), `four_face_cert.py` (`397,778` checks), and `stability_cert.py` (`917,642` checks).

---

## Cross-Channel Release Index (`v0.9.0`)

- **GitHub Repository & Release Tag `v0.9.0`:** [`https://github.com/ycmath/cubic-meet-join-parity-rigidity`](https://github.com/ycmath/cubic-meet-join-parity-rigidity) ([Release `v0.9.0`](https://github.com/ycmath/cubic-meet-join-parity-rigidity/releases/tag/v0.9.0))
- **Zenodo Concept DOI (cite all versions):** [`https://doi.org/10.5281/zenodo.25383891`](https://doi.org/10.5281/zenodo.25383891) (`v0.9.0` Version DOI: [`https://doi.org/10.5281/zenodo.25383892`](https://doi.org/10.5281/zenodo.25383892))
- **alphaXiv (`AI Track`, published):** [`https://www.alphaxiv.org/abs/2612.parity-rigidity-meet-join-statistics`](https://www.alphaxiv.org/abs/2612.parity-rigidity-meet-join-statistics)
- **HAL Preprint (`hal-05916003v1`):** [`https://hal.science/hal-05916003`](https://hal.science/hal-05916003) (deposited `2026-12-18`, awaiting standard HAL moderation)

---

## Citation (`BibTeX`)

```bibtex
@misc{Yang2026ParityRigidity,
  author       = {Yang, Won Chul},
  title        = {Parity Rigidity from Cubic Meet--Join Statistics on the Boolean Cube},
  year         = {2026},
  month        = dec,
  version      = {0.9.0},
  doi          = {10.5281/zenodo.25383891},
  howpublished = {HAL hal-05916003v1; alphaXiv AI Track; Zenodo},
  note         = {Open-access AI-assisted preprint (v0.9.0); ORCID: 0009-0004-6447-2688},
  url          = {https://github.com/ycmath/cubic-meet-join-parity-rigidity}
}
```

---

## Licensing

- **Verification code and repository metadata (`supplement/`, scripts, `CITATION.cff`, `README.md`):** [MIT License](LICENSE).
- **Manuscript (`paper/Parity_Rigidity_Cubic_Meet_Join_v0_9_0.{pdf,tex}`):** Freely reusable under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) (or `MIT` where code/excerpts apply).
