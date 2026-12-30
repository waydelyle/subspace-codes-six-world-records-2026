# Six New Lower Bounds for Constant-Dimension Subspace Codes Over $\mathbb{F}_2$ and $\mathbb{F}_3$

Exhaustively verified witness files, standalone C++20 verification code, and reproducible combinatorial search solvers establishing **six new lower bounds** for constant-dimension subspace codes $A_q(n, d; k)$ over $\mathbb{F}_2$ and $\mathbb{F}_3$ as of December 30, 2026.

## Summary of Verified World Records

| Parameter | Highest Prior Lower Bound | Conditional ES Multilevel Bound<sup>1</sup> | Live Upper Bound | Verified New Lower Bound | Net Gain | Verification Scope |
|---|---:|---:|---:|---:|---:|---|
| $A_2(12, 6; 4)$ | 66,862 (Bayreuth 2019)<sup>2</sup> | 66,839 | 79,170 | **66,889** ($2^{16} + 1,353$) | **+27** (+50 vs Kurz) | Explicit 66,889 words (2,341,115 distinct 2-spaces) + LMRD (65,535 matrices, 914,628 supp pairs) |
| $A_2(13, 8; 6)$ | 2,097,225 (Kurz Dec 2026) | 2,097,425 | 2,266,956 | **2,097,485** ($2^{21} + 333$) | **+260** (**+60** vs ES) | Exhaustive 2,097,151 MRD matrices + 55,278 supp pairs + algebraic cross-distance check |
| $A_2(15, 8; 5)$ | 1,052,711 (Kurz Dec 2026) | 1,052,743 | 1,151,073 | **1,052,749** ($2^{20} + 4,173$) | **+38** (**+6** vs ES) | Exhaustive 1,048,575 MRD matrices + 8,704,878 supp pairs + cross check (built 100% from scratch) |
| $A_2(14, 8; 6)$ | 16,778,525 (Kurz Dec 2026) | 16,781,597 | 18,756,451<sup>3</sup> | **16,779,097** ($2^{24} + 1,881$) | **+572** | Exhaustive 16,777,215 MRD matrices + 1,768,140 supp pairs + cross check |
| $A_2(13, 6; 5)$ | 16,849,912 (He et al. Nov 2026) | 16,849,912 | 20,918,754 | **16,855,591** ($2^{24} + 78,375$) | **+5,679** | Exhaustive 16,777,215 MRD matrices + 12,148,125 distinct canonical 3-spaces + cross check |
| $A_3(10, 6; 5)$ | 14,349,660 (Bayreuth 2019 / FKL 2020)<sup>4</sup> | 14,349,660 | 14,886,440 | **14,350,117** ($3^{15} + 1,210$) | **+457** | Exhaustive 14,348,906 $\mathbb{F}_3$ MRD matrices + 731,445 supp pairs (**100% ternary LMRD ceiling**) |

<sup>1</sup> **Conditional Etzion-Silberstein (ES) multilevel bounds** from Sascha Kurz (`arXiv:2112.11766v4`, Dec 21, 2026, **Appendix B, Table B.1**) and Feng, Kurz, and Liu (`arXiv:2011.06937`, 2020). These values denote $\overline{M}_2(n, d; k)$: **conditional lower bounds** equal to the maximum cardinality achievable within the Echelon-Ferrers / multilevel construction class *assuming the Etzion-Silberstein conjecture*. They are **not** general upper bounds on $A_2(n, d; k)$. Surpassing them unconditionally at $A_2(13, 8; 6)$ (`+60`) and $A_2(15, 8; 5)$ (`+6`) proves that LMRD-plus-supplement lifting outperforms the entire multilevel skeleton-code class on these parameters even if the ES conjecture holds.  
<sup>2</sup> For $A_2(12, 6; 4)$, the highest prior published lower bound is `66,862` (`2^16 + 1,326`) in the 2019 Bayreuth tables (`arXiv:1601.02864v3`), giving a primary net gain of **`+27`**. Kurz's Dec 21, 2026 Table 7.1 (`arXiv:2112.11766v4`) lists `66,839` (`2^16 + 1,303`, Heinlein 2019 `arXiv:1801.04803`), relative to which the gain is `+50`.  
<sup>3</sup> Live upper bound for $A_2(14, 8; 6)$ updated to **`18,756,451`** from KARMA Research's Dec 27, 2026 axiom-free Lean 4 proof (`doi:10.5281/zenodo.25673147`), which also tightened the inner seed upper bound to $A_2(10, 6; 4) \le 4,974$.  
<sup>4</sup> **Transparent ternary baseline caveat:** `14,349,660` is verified from Bayreuth 2019 (`arXiv:1601.02864v3`) and the exact multilevel optimum $M_3(10, 6; 5) = 3^{15} + 3^6 + 2 \cdot 3^2 + 2 \cdot 3$ in Feng, Kurz, and Liu (`arXiv:2011.06937`, 2020). Kurz's Dec 21, 2026 Table 7.1 is binary-only ($q = 2$), live `subspacecodes.uni-bayreuth.de` timed out on December 30, 2026, and paywalled 2026 journal PDFs (such as He et al., *Designs, Codes and Cryptography* 94: Art. 225, Nov 2026, `doi:10.1007/s10623-026-01972-1`) could not be inspected directly for $q = 3$. Regardless, `14,350,117` achieves 100% saturation of the exact theoretical ternary LMRD ceiling $3^{15} + \left[\begin{smallmatrix}5\\3\end{smallmatrix}\right]_3 = 14,348,907 + 1,210$.

## Diagnostic Overview

![Diagnostic overview of the six verified constant-dimension subspace code world records](figures/subspace_records_diagnostic.png)

## Mathematical Framework and Attribution

All six constructions operate within the established **lifted MRD (LMRD) plus supplementary seed** framework for parameters satisfying $d/2 \le k < d$ (so $\Lambda = \lfloor 2k/d \rfloor = 1$):

- **Etzion and Silberstein (2013, Theorem 10)** (*IEEE Trans. Inf. Theory* 59(2):1004-1017), **Heinlein (2019, Prop. 1 and Section V, `arXiv:1801.04803`)** (*IEEE Trans. Inf. Theory* 65(8):4822-4830), and **Kurz (2020, Corollary 9; `arXiv:2112.11766v4`, Dec 21, 2026, Theorem 4.30)** establish the structural LMRD ceiling
  $$A_q^{\mathrm{LMRD}}(n, d; k) \le q^{(n-k)(k - d/2 + 1)} + A_q\bigl(n-k,\; 2(d-k);\; d/2\bigr)$$
  and the general lifting paradigm of pairing a Gabidulin LMRD base $\mathcal{L}$ with supplementary $k$-spaces $W$ meeting the special subspace $S = \{0\}^k \times \mathbb{F}_q^{n-k}$ in dimension at least $d/2$.
- **Algorithmic contribution of this repository:** Within this established algebraic framework, we replace naive greedy lifting with four specialized C++20 combinatorial solvers:
  1. **Degree-ordered CSP lifting** (`A_2(12, 6; 4)` and `A_2(15, 8; 5)`), lifting 100% of the seed codewords (`1,353/1,353` and `4,173/4,173`);
  2. **L1-cache dual-functional simulated annealing** (`A_2(13, 8; 6)`), reaching exact zero conflict energy $E = 0$ at 8.33M steps (0.91s) to lift all `333/333` codewords;
  3. **L1-cache bijection-swap simulated annealing with joint lift optimization** (`A_3(10, 6; 5)`), reaching $E = 0$ at 40.85M steps (15.48s) to saturate all `1,210/1,210` ternary 3-spaces of $\mathbb{F}_3^5$;
  4. **L2-cache dual-line min-conflicts** (`A_2(14, 8; 6)`) and **64-bit open-addressing 3-space hash packing with kick-1 cuckoo eviction** (`A_2(13, 6; 5)`).
- **Relation to prior work by Wayde Lyle:** This repository is a direct, non-overlapping continuation of Wayde Lyle's December 29, 2026 release (`waydelyle/subspace-codes-a2-11-12-6-5`, `doi:10.5281/zenodo.25770002`), which covered $A_2(11, 6; 5) \ge 263,539$ and $A_2(12, 6; 5) \ge 2,108,963$ exclusively (zero parameter overlap with the six tuples reported here).

## Independent Verification

Run the standalone zero-shared-code C++20 verifier across all 7 witness files (6 constructions; `A_2(12, 6; 4)` is supplied in both full explicit and LMRD-compressed formats) plus 11 hostile negative controls:

```bash
bash verification/run_verify.sh
```

Verify file integrity against the complete SHA-256 manifest:

```bash
shasum -a 256 -c SHA256SUMS
```

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── .zenodo.json
├── SHA256SUMS
├── paper/
│   └── TECHNICAL_NOTE.md
├── witnesses/
│   ├── witness_a2_12_6_4_66889_explicit.txt
│   ├── witness_a2_12_6_4_66889_lmrd.txt
│   ├── witness_a2_13_8_6_2097485_lmrd.txt
│   ├── witness_a2_15_8_5_1052749_lmrd.txt
│   ├── witness_a2_14_8_6_16779097_lmrd.txt
│   ├── witness_a2_13_6_5_16855591_lmrd.txt
│   └── witness_a3_10_6_5_14350117_lmrd.txt
├── verification/
│   ├── verify_cdc.cpp
│   ├── solve_cdc_records.cpp
│   ├── solve_a2_15_8_5.cpp
│   ├── solve_a3_10_6_5.cpp
│   ├── probe_a3_6_4_3.cpp
│   └── run_verify.sh
├── data/
│   └── dead_end_ledger.csv
└── figures/
    ├── make_diagnostic_figure.py
    └── subspace_records_diagnostic.png
```

## License

Released under the [MIT License](LICENSE).
