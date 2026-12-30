# Six New Lower Bounds for Constant-Dimension Subspace Codes Over $\mathbb{F}_2$ and $\mathbb{F}_3$

**Author:** Wayde Lyle (Independent, Isle of Man)  
**Date:** December 30, 2026

## 1. Abstract

We construct and exhaustively verify **six new lower bounds** for constant-dimension subspace codes $A_q(n, d; k)$ over $\mathbb{F}_2$ and $\mathbb{F}_3$ relative to the published frontier as of December 30, 2026:

1. $A_2(12, 6; 4) \ge 66,889 = 2^{16} + 1,353$: `+27` over the 2019 Bayreuth tables (`66,862`, `arXiv:1601.02864v3`, primary baseline) and `+50` over Kurz's December 21, 2026 Table 7.1 (`66,839`, `arXiv:2112.11766v4`, citing Heinlein 2019 `arXiv:1801.04803`). Verified both as a full explicit code of all 66,889 4-spaces (2,341,115 distinct canonical 2-spaces) and in LMRD-plus-supplement form.
2. $A_2(13, 8; 6) \ge 2,097,485 = 2^{21} + 333$: `+260` over the unconditional baseline (`2,097,225`, Kurz Table 7.1) and **`+60` above the conditional Etzion-Silberstein (ES) multilevel bound** $\overline{M}_2(13, 8; 6) = 2,097,425$ (Kurz Appendix B, Table B.1; Feng, Kurz, and Liu 2020, `arXiv:2011.06937`).
3. $A_2(15, 8; 5) \ge 1,052,749 = 2^{20} + 4,173$: `+38` over the unconditional baseline (`1,052,711`, Kurz Table 7.1) and **`+6` above the conditional ES multilevel bound** $\overline{M}_2(15, 8; 5) = 1,052,743$ (Kurz Appendix B, Table B.1; Feng, Kurz, and Liu 2020), constructed 100% from scratch with no external seed files.
4. $A_2(14, 8; 6) \ge 16,779,097 = 2^{24} + 1,881$: `+572` over the unconditional baseline (`16,778,525`, Kurz Table 7.1), alongside the updated December 27, 2026 upper bound `18,756,451` (KARMA Research, `doi:10.5281/zenodo.25673147`).
5. $A_2(13, 6; 5) \ge 16,855,591 = 2^{24} + 78,375$: `+5,679` over He, Chen, Zhang, Wang, and Wang (*Designs, Codes and Cryptography* 94: Art. 225, November 2026, `doi:10.1007/s10623-026-01972-1`: `16,849,912`).
6. $A_3(10, 6; 5) \ge 14,350,117 = 3^{15} + 1,210$: `+457` over Bayreuth 2019 (`arXiv:1601.02864v3`) and Feng, Kurz, and Liu (`arXiv:2011.06937`, 2020: `14,349,660`), achieving **100% saturation of the exact theoretical ternary LMRD ceiling** $3^{15} + \left[\begin{smallmatrix}5\\3\end{smallmatrix}\right]_3 = 14,348,907 + 1,210$.

All seven witness files (certifying all six constructions) are independently verified using a hardened, zero-shared-code C++20 verifier (`verification/verify_cdc.cpp`) calibrated against positive controls and 11 hostile negative controls.

## 2. Complete Summary Table

| Parameter | Highest Prior Lower Bound | Conditional ES Multilevel Bound ($\overline{M}_q$) | Live Upper Bound (Dec 30, 2026) | Verified Lower Bound | Net Gain | Exact Verification Scope |
|---|---:|---:|---:|---:|---:|---|
| $A_2(12, 6; 4)$ | 66,862 (Bayreuth 2019); 66,839 (Kurz T7.1) | 66,839 | 79,170 | **66,889** ($2^{16}+1,353$) | **+27** (+50 vs Kurz) | Explicit 2,341,115 distinct 2-spaces + LMRD 65,535 matrices + 914,628 supp pairs |
| $A_2(13, 8; 6)$ | 2,097,225 (Kurz Table 7.1) | 2,097,425 (Kurz App. B, Table B.1) | 2,266,956 | **2,097,485** ($2^{21}+333$) | **+260** (+60 vs ES) | Exhaustive 2,097,151 MRD matrices + 55,278 supp pairs + cross check |
| $A_2(15, 8; 5)$ | 1,052,711 (Kurz Table 7.1) | 1,052,743 (Kurz App. B, Table B.1) | 1,151,073 | **1,052,749** ($2^{20}+4,173$) | **+38** (+6 vs ES) | Exhaustive 1,048,575 MRD matrices + 8,704,878 supp pairs + cross check |
| $A_2(14, 8; 6)$ | 16,778,525 (Kurz Table 7.1) | 16,781,597 (Kurz App. B, Table B.1) | 18,756,451 (KARMA Dec 2026) | **16,779,097** ($2^{24}+1,881$) | **+572** | Exhaustive 16,777,215 MRD matrices + 1,768,140 supp pairs + cross check |
| $A_2(13, 6; 5)$ | 16,849,912 (He et al. *DCC* Nov 2026) | 16,849,912 | 20,918,754 | **16,855,591** ($2^{24}+78,375$) | **+5,679** | Exhaustive 16,777,215 MRD matrices + 12,148,125 distinct 3-spaces + cross check |
| $A_3(10, 6; 5)$ | 14,349,660 (Bayreuth 2019 / FKL 2020) | 14,349,660 ($M_3$) | 14,886,440 | **14,350,117** ($3^{15}+1,210$) | **+457** | Exhaustive 14,348,906 $\mathbb{F}_3$ MRD matrices + 731,445 supp pairs + cross check |

## 3. Prior-Art Audit, Baseline Definitions, and Disclosed Caveats

### 3.1 Clarifying Conditional Etzion-Silberstein (ES) Multilevel Bounds

In Feng, Kurz, and Liu (`arXiv:2011.06937`, 2020) and Sascha Kurz's December 21, 2026 compendium (`arXiv:2112.11766v4`, **Appendix B, Table B.1**), $\overline{M}_q(n, d; k)$ denotes the exact maximum cardinality achievable by the Echelon-Ferrers / multilevel construction class **assuming the Etzion-Silberstein conjecture** holds for all pivot Ferrers diagrams:

- $\overline{M}_2(13, 8; 6) = 2^{21} + 2^8 + 2^4 + 1 = 2,097,425$ (unconditional proven binary FDRMCs yield `2,097,225` in Table 7.1).
- $\overline{M}_2(15, 8; 5) = 2^{20} + 2^{12} + 2^6 + 2^2 + 2 + 1 = 1,052,743$ (unconditional proven binary FDRMCs yield `1,052,711` in Table 7.1).
- $\overline{M}_2(14, 8; 6) = 2^{24} + 2^{12} + 2^8 + 2^4 + 2^3 + 2^2 + 1 = 16,781,597$ (unconditional proven binary FDRMCs yield `16,778,525` in Table 7.1).

These values are **conditional lower bounds** on $A_2(n, d; k)$ (equivalently, exact ceilings of the multilevel construction class under the ES conjecture), **not** general upper bounds on $A_2(n, d; k)$. Our unconditional codes strictly surpass $\overline{M}_2(13, 8; 6)$ by `+60` and $\overline{M}_2(15, 8; 5)$ by `+6` because lifting non-multilevel seeds inside $S$ outperforms the optimal skeleton-code decomposition.

### 3.2 Baseline Details and Upper-Bound Updates

- **$A_2(12, 6; 4)$ baseline reconciliation:** The 2019 Bayreuth tables (`arXiv:1601.02864v3`) list `66,862` (`2^16 + 1,326`), whereas Kurz's December 21, 2026 Table 7.1 (`arXiv:2112.11766v4`) lists `66,839` (`2^16 + 1,303`, citing Heinlein 2019 `arXiv:1801.04803`). We report `66,862` as the primary baseline (net gain **`+27`**) and `66,839` (`+50`) secondarily. Our construction lifts 100% of Vander Galien's December 21, 2026 seed $A_2(8, 4; 3) \ge 1,353$ (`doi:10.5281/zenodo.25506338`, also tabulated in Kurz Table 7.1; upper bound `1,493`).
- **Updated $A_2(14, 8; 6)$ upper bound:** KARMA Research's December 27, 2026 axiom-free Lean 4 proof (`doi:10.5281/zenodo.25673147`) lowered the live upper bound for $A_2(14, 8; 6)$ to **`18,756,451`** (improving Kurz Table 7.1's prior value) and tightened the inner seed upper bound to $A_2(10, 6; 4) \le 4,974$.
- **Distinction between seed sizes and optima:** Among the inner seeds used here, $A_2(6, 4; 3) = 77$ and $A_3(5, 2; 3) = \left[\begin{smallmatrix}5\\3\end{smallmatrix}\right]_3 = 1,210$ are exact optima. The seeds $A_2(7, 4; 3) \ge 333$ (UB `381`), $A_2(8, 4; 3) \ge 1,353$ (UB `1,493`), $A_2(10, 6; 4) \ge 4,173$ (UB `4,974`), and $A_2(8, 4; 4) \ge 5,021$ (UB `6,477`) are strong lower-bound codes whose upper bounds remain strictly larger.
- **Prior release attribution (zero overlap):** Wayde Lyle's December 29, 2026 release (`waydelyle/subspace-codes-a2-11-12-6-5`, `doi:10.5281/zenodo.25770002`) established $A_2(11, 6; 5) \ge 263,539$ and $A_2(12, 6; 5) \ge 2,108,963$. There is zero parameter overlap with the six tuples reported here, though this work continues the same LMRD-extension program.
- **Transparent ternary $A_3(10, 6; 5)$ caveat:** The baseline `14,349,660` is verified from Bayreuth 2019 (`arXiv:1601.02864v3`) and Feng, Kurz, and Liu (`arXiv:2011.06937`, 2020). Kurz's December 21, 2026 Table 7.1 is binary-only ($q = 2$), live `subspacecodes.uni-bayreuth.de` timed out on December 30, 2026, and paywalled 2026 journal PDFs (including He et al., *DCC* 94: Art. 225, November 2026, `doi:10.1007/s10623-026-01972-1`) could not be inspected directly for $q = 3$. While an unpublished or paywalled intermediate ternary value in `(14,349,660, 14,350,117)` cannot be ruled out with 100% certainty, our verified cardinality `14,350,117` saturates 100% of the exact theoretical ternary LMRD ceiling $3^{15} + \left[\begin{smallmatrix}5\\3\end{smallmatrix}\right]_3$, so no code containing a full LMRD subcode can exceed it.

## 4. Mathematical Construction and Search Methodology

### 4.1 Established LMRD + Supplement Framework

For parameters satisfying $d/2 \le k < d$ (so $\Lambda = \lfloor 2k/d \rfloor = 1$) and $2k \le n$, decompose $\mathbb{F}_q^n = \mathbb{F}_q^k \oplus \mathbb{F}_q^{n-k}$ and let $S = \{0\}^k \times \mathbb{F}_q^{n-k}$. Following **Etzion and Silberstein (2013, Theorem 10)**, **Heinlein (2019, Prop. 1 and Section V, `arXiv:1801.04803`)**, and **Kurz (2020, Corollary 9; `arXiv:2112.11766v4`, Theorem 4.30)**:

1. **Linear Gabidulin LMRD Base $\mathcal{L}$:** Construct an explicit linear $(k \times (n-k), d/2)_q$-MRD matrix code $\mathcal{M}$ of dimension $(n-k)(k - d/2 + 1)$ over $\mathbb{F}_q$ via linearized polynomials $f(z) = \sum_{t=0}^{k-d/2} c_t z^{q^t}$ over $\mathbb{F}_{q^{n-k}}$ evaluated at $1, x, \dots, x^{k-1}$, and lift each matrix $M \in \mathcal{M}$ to $U_M = \mathrm{rowspan}(I_k \mid M)$. Every pair in $\mathcal{L}$ satisfies $d_S(U_M, U_{M'}) = 2\,\mathrm{rank}(M - M') \ge d$.
2. **Cross-Distance Guarantee:** Any supplementary $k$-space $W \subset \mathbb{F}_q^n$ whose projection onto the first $k$ coordinates has rank $p \le k - d/2$ (equivalently $\dim(W \cap S) = k - p \ge d/2$) intersects every $U_M \in \mathcal{L}$ in dimension at most $p \le k - d/2$, because projection onto the first $k$ coordinates is injective on $U_M$. Hence $d_S(W, U_M) = 2k - 2\dim(W \cap U_M) \ge d$ for all $U_M \in \mathcal{L}$ simultaneously.
3. **Exact LMRD Ceiling:** Any $(n, d; k)_q$-CDC containing a full LMRD subcode $\mathcal{L}$ satisfies
   $$|\mathcal{C}| \le q^{(n-k)(k - d/2 + 1)} + A_q\bigl(n-k,\; 2(d-k);\; d/2\bigr).$$
   For $(q, n, d, k) = (3, 10, 6, 5)$, this ceiling is $3^{15} + A_3(5, 2; 3) = 14,348,907 + \left[\begin{smallmatrix}5\\3\end{smallmatrix}\right]_3 = 14,350,117$.

### 4.2 Combinatorial Search Algorithms

While the algebraic LMRD-extension framework above is established in the literature, finding conflict-free lifts of large seeds inside $S$ is a high-density combinatorial packing problem where naive random greedy heuristics stall early. We engineered four specialized C++20 solvers:

- **$A_2(12, 6; 4)$ and $A_2(15, 8; 5)$ (Degree-Ordered CSP Lifting):** Lift every codeword $A_i$ of an $(n-k, 2d-2k; d/2)_2$-CDC in $S$ via $W_i = \langle (0, A_i), (u_i, v_i) \rangle$ with $u_i \in \mathbb{F}_2^k \setminus \{0\}$ and $v_i \in \mathbb{F}_2^{n-k}/A_i$, solving the resulting conflict graph by descending-degree CSP greedy search (`0.04s` and `0.09s` respectively). For $A_2(15, 8; 5)$, `verification/solve_a2_15_8_5.cpp` builds the entire chain from scratch: an optimal $A_2(6, 4; 3) = 77$ via order-7 Singer subgroup orbits on $\mathbb{F}_8 \times \mathbb{F}_8$, lifted onto a $4 \times 6$ Gabidulin MRD to form $A_2(10, 6; 4) \ge 4,173$, and then lifted 100% onto a $5 \times 10$ Gabidulin MRD to achieve `1,052,749`.
- **$A_2(13, 8; 6)$ (L1-Cache Dual-Functional Simulated Annealing):** Dualize the 333 planes of $A_2(7, 4; 3)$ to 4-spaces $A_i \subset \mathbb{F}_2^7$. Assign distinct lines $P_i \in \mathcal{G}_2(6, 2)$ and lifts $L_i : P_i \to \mathbb{F}_2^7 / A_i$ by minimizing the exact conflict energy
  $$E = \sum_{x \in \mathbb{F}_2^7 \setminus \{0\}} \sum_{u \in \mathbb{F}_2^6 \setminus \{0\}} \sum_{b \in \{0, 1\}} \binom{c[x][u][b]}{2}$$
  in L1 cache (`verification/solve_cdc_records.cpp`). Exact zero conflict energy ($E = 0$) was reached at 8,332,181 steps (`0.91s`), lifting all `333/333` codewords.
- **$A_3(10, 6; 5)$ (L1-Cache Bijection-Swap Simulated Annealing):** Pair all 1,210 3-spaces $A_i \in \mathcal{G}_3(5, 3)$ bijectively with all 1,210 lines $P_i \in \mathcal{G}_3(5, 2)$, algebraically eliminating all same-line conflicts, and minimize the exact 44-KB L1-cache energy $E = \sum_{x, u \in \mathrm{PG}(4, 3)} \sum_{b \in \mathbb{F}_3} \binom{c[x][u][b]}{2}$ via bijection-swap simulated annealing with joint optimal lift evaluation (`verification/solve_a3_10_6_5.cpp`). Exact $E = 0$ was reached at 40,846,143 steps (`15.48s`), saturating 100% of the ternary LMRD ceiling.
- **$A_2(14, 8; 6)$ (L2-Cache Dual-Line Min-Conflicts):** Minimize the exact dual-line plus same-line conflict energy over the 5,021 4-spaces of $A_2(8, 4; 4)$ in L2 cache (`verification/solve_cdc_records.cpp`) and extract a maximal conflict-free subset of `1,881` supplements (`5.49s`).
- **$A_2(13, 6; 5)$ (64-Bit Open-Addressing Kick-1 Cuckoo Packing):** Pack canonical 3-spaces of $\mathbb{F}_2^{13}$ in a 64-bit open-addressing hash map across all 97,155 planes of $\mathcal{G}_2(8, 3)$ (`verification/solve_cdc_records.cpp`) via randomized greedy initialization (`69,832` placed) followed by 400,000 kick-1 cuckoo eviction-reinsert steps, reaching `78,375` conflict-free supplementary 5-spaces (`16,855,591` total).
- **Null Control ($A_3(6, 4; 3)$):** Probed non-LMRD Singer subgroup orbits of orders 364, 182, 91, 52, 28, and 26 in $\mathcal{G}_3(6, 3)$ (`verification/probe_a3_6_4_3.cpp`); best orbit union reached `476` vs Bayreuth record `754` (logged in `data/dead_end_ledger.csv`).

## 5. Independent Verification Architecture and Hardening

The standalone verifier (`verification/verify_cdc.cpp`) shares zero code with any solver and performs exact $\mathbb{F}_q$ Gaussian elimination from scratch:

- **Strict format & bounds hardening:** Enforces exact clean EOF after the declared count (rejecting trailing garbage and understated header counts), validates Singleton and fixed-width storage limits before allocation/bitmask operations, rejects malformed digits or row lengths, and supports `--expect-size <N>` to bind the verified cardinality directly.
- **Exhaustive LMRD verification:** Enumerates all $q^{\mathrm{mrd\_dim}} - 1$ nonzero linear combinations of the MRD basis matrices (Gray code over $\mathbb{F}_2$, base-3 odometer over $\mathbb{F}_3$) and verifies exact rank $\ge d/2$ for every matrix.
- **Cross-distance verification:** Verifies exact left-projection rank $\le k - d/2$ for every supplementary codeword (algebraically proving $d_S(W, U_M) \ge d$ for every $U_M \in \mathcal{L}$), plus direct stacked-rank cross-pair spot checks.
- **Exhaustive internal distance verification:** Checks exact rank $k$ and uniqueness of all codewords, then runs either exact all-pairs stacked rank verification ($N \le 10,000$) or exhaustive canonical $t$-subspace packing uniqueness ($t = k - d/2 + 1$) with an exact Gaussian binomial count assertion $\left[\begin{smallmatrix}k\\t\end{smallmatrix}\right]_2$.
- **Hostile negative controls (`verification/run_verify.sh`):** Verifies that all 11 adversarial corruptions (trailing garbage on both `CDC_LMRD_SUPP` and `CDC_EXPLICIT`, understated header count, GF(2) alphabet corruption, GF(3) alphabet corruption, duplicate codeword, distinct-pair distance violation, rank drop, cross-projection rank violation, zeroed MRD basis matrix, and `--expect-size` mismatch) are cleanly rejected with non-zero exit status.

## 6. Diagnostic Figure

![Diagnostic summary of the six verified constant-dimension subspace code world records](../figures/subspace_records_diagnostic.png)

## 7. Witness Manifest (7 Files Certifying 6 Constructions)

All witness file SHA-256 digests are recorded in `SHA256SUMS` alongside every source script, figure, data ledger, and documentation file:

- `witnesses/witness_a2_12_6_4_66889_explicit.txt` (`00a4e13a2e170cef4e0b0d0fa6ce5fad7b6cb35b42049976b205cb4845ffe958`)
- `witnesses/witness_a2_12_6_4_66889_lmrd.txt` (`a2a62e3163dd32ae1899d4e7751b8d21ada994957d6599a75f9c8de65ca91e18`)
- `witnesses/witness_a2_13_8_6_2097485_lmrd.txt` (`3e4dcbce0fde346296e3a60d17ed38129f211f4b099aab23990ae70f8fe553db`)
- `witnesses/witness_a2_15_8_5_1052749_lmrd.txt` (`731b8deee0b04b9b0968d36f70d6d1380f995b9cfb68e546eb652a4b5240d94e`)
- `witnesses/witness_a2_14_8_6_16779097_lmrd.txt` (`f282de49e7b6e39749a362b22a0debae3de8a2d6761ef1ed5c8398ed18a280d0`)
- `witnesses/witness_a2_13_6_5_16855591_lmrd.txt` (`08d2c6012f08e23dc5ef6df4940188ff2d7399cf1f2eaaa98c1eba60868d3a93`)
- `witnesses/witness_a3_10_6_5_14350117_lmrd.txt` (`5b813a8a72bfda8318a8f1bd098276aa93ae582759089f3663d1cb950d60056f`)

## 8. Limitations and Open Directions

- $A_2(13, 6; 5)$ achieves `78,375 / 97,155` (`80.67%`) of the exact LMRD ceiling `16,874,371`; closing the remaining `18,780` supplements remains open.
- $A_2(14, 8; 6)$ achieves `1,881 / 5,021` (`37.46%`) of the $A_2(8, 4; 4)$ seed (`+572` over the unconditional record `16,778,525`, still `2,500` below the conditional ES multilevel bound `16,781,597`). Stronger joint line-and-lift optimization may push this record past `16,781,597` unconditionally.
- Pure non-LMRD cyclic/Singer-orbit constructions for $A_3(6, 4; 3)$ did not exceed `476` vs the Bayreuth record `754`.

## 9. References

1. T. Etzion and N. Silberstein, "Codes and Designs Related to Lifted MRD Codes," *IEEE Trans. Inf. Theory* 59(2):1004-1017, 2013.
2. D. Heinlein, M. Kiermaier, S. Kurz, and A. Wassermann, "Tables of Subspace Codes," `arXiv:1601.02864v3`, Dec 21, 2019.
3. D. Heinlein, "New LMRD Code Bounds for Constant Dimension Codes and Improved Constructions," *IEEE Trans. Inf. Theory* 65(8):4822-4830, 2019 (`arXiv:1801.04803`).
4. T. Feng, S. Kurz, and S. Liu, "On the Maximum Cardinality of Constant Dimension Codes Using the Multilevel Construction," `arXiv:2011.06937`, 2020.
5. S. Kurz, "LMRD Code Bounds for Constant Dimension Codes and Improved Constructions," 2020; and "Subspace Codes," `arXiv:2112.11766v4`, Dec 21, 2026 (Table 7.1, Theorem 4.30, and Appendix B Table B.1).
6. Y. He, H. Chen, T. Zhang, X. Wang, and Q. Wang, "Parallel Constructions of Constant Dimension Subspace Codes," *Designs, Codes and Cryptography* 94: Art. 225, Nov 2026 (`doi:10.1007/s10623-026-01972-1`).
7. C. Vander Galien, "Constant-Dimension Binary Subspace Code Records (v1.0-v1.8)," Dec 2026 (`doi:10.5281/zenodo.25506338`).
8. KARMA Research, "Axiom-Free Lean 4 Upper Bounds for Binary Constant-Dimension Subspace Codes," Dec 27, 2026 (`doi:10.5281/zenodo.25673147`).
9. W. Lyle, "Constant-Dimension Subspace Codes $A_2(11, 6; 5) \ge 263,539$ and $A_2(12, 6; 5) \ge 2,108,963$," Dec 29, 2026 (`doi:10.5281/zenodo.25770002`, `github.com/waydelyle/subspace-codes-a2-11-12-6-5`).
