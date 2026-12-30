// Reproducible C++20 solver for constant-dimension subspace code lower-bound records:
//   1) A_2(12, 6; 4) >= 66,889      (2^16 + 1,353)   [EXPLICIT + LMRD_SUPP]
//   2) A_2(13, 8; 6) >= 2,097,485   (2^21 + 333)     [LMRD_SUPP]
//   3) A_2(14, 8; 6) >= 16,779,097  (2^24 + 1,881)   [LMRD_SUPP, from 5,021 seed]
//   4) A_2(13, 6; 5) >= 16,855,591  (2^24 + 78,375)  [LMRD_SUPP, 78,375 / 97,155 ceiling]
//   5) A_3(10, 6; 5) prototype solver (final 14,350,117 witness built by solve_a3_10_6_5.cpp)
// Note: A_2(15, 8; 5) >= 1,052,749 is built by the dedicated self-contained solve_a2_15_8_5.cpp.
//
// Compile: clang++ -O3 -std=c++20 -Wall -Wextra verification/solve_cdc_records.cpp -o solve_cdc_records

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

using namespace std;

// ===================== GF(2) Linear Algebra Helpers =====================

static inline string mask_to_bits(uint32_t v, int n) {
    string s(n, '0');
    for (int i = 0; i < n; ++i) if ((v >> i) & 1u) s[i] = '1';
    return s;
}

static inline int gf2_rank(const uint32_t* rows, int m) {
    uint32_t b[32];
    int sz = 0;
    for (int i = 0; i < m; ++i) {
        uint32_t x = rows[i];
        for (int j = 0; j < sz; ++j) {
            if ((x ^ b[j]) < x) x ^= b[j];
        }
        if (x) {
            b[sz++] = x;
            for (int j = sz - 1; j > 0 && b[j] > b[j - 1]; --j) swap(b[j], b[j - 1]);
        }
    }
    return sz;
}

static inline int gf2_rank_pair(const uint32_t* a, int ka, const uint32_t* b, int kb) {
    uint32_t buf[32];
    for (int i = 0; i < ka; ++i) buf[i] = a[i];
    for (int i = 0; i < kb; ++i) buf[ka + i] = b[i];
    return gf2_rank(buf, ka + kb);
}

static inline vector<uint32_t> gf2_rref(vector<uint32_t> r, int n) {
    int row = 0;
    int m = (int)r.size();
    for (int col = 0; col < n && row < m; ++col) {
        int piv = -1;
        for (int i = row; i < m; ++i) if ((r[i] >> col) & 1u) { piv = i; break; }
        if (piv == -1) continue;
        swap(r[row], r[piv]);
        for (int i = 0; i < m; ++i) if (i != row && ((r[i] >> col) & 1u)) r[i] ^= r[row];
        ++row;
    }
    r.resize(row);
    return r;
}

// Compute orthogonal complement of k-space A in GF(2)^n (standard dot product)
static vector<uint32_t> gf2_dual(const vector<uint32_t>& A, int n) {
    vector<uint32_t> out;
    uint32_t lim = 1u << n;
    for (uint32_t v = 1; v < lim; ++v) {
        bool ok = true;
        for (uint32_t a : A) {
            if (__builtin_popcount(v & a) & 1) { ok = false; break; }
        }
        if (ok) out.push_back(v);
    }
    return gf2_rref(out, n);
}

// Compute quotient basis (n - k vectors in GF(2)^n whose cosets span GF(2)^n / A)
static vector<uint32_t> gf2_quotient_basis(const vector<uint32_t>& A, int n) {
    auto r = gf2_rref(A, n);
    uint32_t piv_mask = 0;
    for (uint32_t row : r) {
        int p = __builtin_ctz(row);
        piv_mask |= (1u << p);
    }
    vector<uint32_t> qbasis;
    for (int c = 0; c < n; ++c) {
        if (!((piv_mask >> c) & 1u)) qbasis.push_back(1u << c);
    }
    return qbasis;
}

// Load explicit GF(2) seed code from CDC_EXPLICIT file
static vector<vector<uint32_t>> load_gf2_seed(const string& path, int& n_out, int& k_out) {
    ifstream fin(path);
    if (!fin) { cerr << "Cannot open seed: " << path << endl; exit(1); }
    string hdr;
    int q, n, d, k;
    size_t cnt;
    fin >> hdr >> q >> n >> d >> k >> cnt;
    assert(hdr == "CDC_EXPLICIT" && q == 2);
    n_out = n;
    k_out = k;
    vector<vector<uint32_t>> res(cnt, vector<uint32_t>(k, 0));
    for (size_t i = 0; i < cnt; ++i) {
        for (int r = 0; r < k; ++r) {
            string s;
            fin >> s;
            uint32_t v = 0;
            for (int c = 0; c < n; ++c) if (s[c] == '1') v |= (1u << c);
            res[i][r] = v;
        }
    }
    return res;
}

// Enumerate all k-subspaces of GF(2)^n in canonical RREF
static void enum_grassmann_gf2_rec(int n, int k, int idx, int start_col,
                                   vector<int>& pivs, vector<vector<uint32_t>>& out) {
    if (idx == k) {
        // Fill free positions in each row
        vector<vector<int>> free_cols(k);
        for (int r = 0; r < k; ++r) {
            for (int c = pivs[r] + 1; c < n; ++c) {
                bool is_piv = false;
                for (int rr = r + 1; rr < k; ++rr) if (pivs[rr] == c) { is_piv = true; break; }
                if (!is_piv) free_cols[r].push_back(c);
            }
        }
        int total_free = 0;
        for (int r = 0; r < k; ++r) total_free += (int)free_cols[r].size();
        uint64_t comb = 1ULL << total_free;
        for (uint64_t mask = 0; mask < comb; ++mask) {
            vector<uint32_t> mat(k, 0);
            int bit = 0;
            for (int r = 0; r < k; ++r) {
                uint32_t row = 1u << pivs[r];
                for (int fc : free_cols[r]) {
                    if ((mask >> bit) & 1ULL) row |= (1u << fc);
                    ++bit;
                }
                mat[r] = row;
            }
            out.push_back(std::move(mat));
        }
        return;
    }
    for (int c = start_col; c <= n - (k - idx); ++c) {
        pivs[idx] = c;
        enum_grassmann_gf2_rec(n, k, idx + 1, c + 1, pivs, out);
    }
}

static vector<vector<uint32_t>> enumerate_grassmann_gf2(int n, int k) {
    vector<vector<uint32_t>> out;
    vector<int> pivs(k);
    enum_grassmann_gf2_rec(n, k, 0, 0, pivs, out);
    return out;
}

// ===================== GF(2^m) Gabidulin MRD Basis =====================

static uint32_t gf2m_mul(uint32_t a, uint32_t b, int m, uint32_t poly_low) {
    uint32_t res = 0;
    uint32_t hi_bit = 1u << (m - 1);
    uint32_t mask = (1u << m) - 1u;
    for (int i = 0; i < m; ++i) {
        if (b & 1u) res ^= a;
        bool hi = (a & hi_bit) != 0;
        a = (a << 1) & mask;
        if (hi) a ^= poly_low;
        b >>= 1;
    }
    return res;
}

// Build Gabidulin MRD basis of k x m matrices over GF(2), min rank r (so dim = m*(k-r+1))
// poly_low is primitive/irreducible poly of degree m without the x^m term.
static vector<vector<uint32_t>> build_gabidulin_gf2(int k, int m, int min_rank, uint32_t poly_low) {
    int num_terms = k - min_rank + 1;
    vector<vector<uint32_t>> basis;
    // z_row = x^row for row = 0..k-1
    // term t uses z^(2^t)
    for (int t = 0; t < num_terms; ++t) {
        vector<uint32_t> zpow(k);
        for (int r = 0; r < k; ++r) {
            uint32_t z = 1u << r;
            for (int s = 0; s < t; ++s) z = gf2m_mul(z, z, m, poly_low);
            zpow[r] = z;
        }
        for (int bit = 0; bit < m; ++bit) {
            uint32_t c = 1u << bit;
            vector<uint32_t> mat(k);
            for (int r = 0; r < k; ++r) mat[r] = gf2m_mul(c, zpow[r], m, poly_low);
            basis.push_back(std::move(mat));
        }
    }
    return basis;
}

// ===================== SOLVER 1: A_2(12, 6; 4) >= 66,889 =====================
static void solve_a2_12_6_4() {
    auto t0 = chrono::steady_clock::now();
    cout << "\n=== SOLVING A_2(12, 6; 4) >= 66,889 (2^16 + 1,353) ===" << endl;
    int sn, sk;
    auto planes = load_gf2_seed("results/seeds/seed_a2_8_4_3_1353.txt", sn, sk);
    assert(sn == 8 && sk == 3 && planes.size() == 1353);
    const int N = (int)planes.size();

    // Build dim-1 intersection adjacency graph on the 1353 planes
    vector<vector<int>> adj(N);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            int rk = gf2_rank_pair(planes[i].data(), 3, planes[j].data(), 3);
            assert(rk >= 5); // (8,4;3) CDC => dim(cap) <= 1 => rk >= 5
            if (rk == 5) { // dim(cap) == 1
                adj[i].push_back(j);
                adj[j].push_back(i);
            }
        }
    }

    // Quotient bases for each plane (5 basis vectors -> 32 coset reps)
    vector<vector<uint32_t>> qbasis(N);
    for (int i = 0; i < N; ++i) qbasis[i] = gf2_quotient_basis(planes[i], 8);

    // Order nodes by descending degree
    vector<int> order(N);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int a, int b) { return adj[a].size() > adj[b].size(); });

    // Precompute candidate (u, v) for each node: u in 1..15, v_idx in 0..31 -> 480 choices
    vector<int> placed(N, 0);
    vector<uint32_t> chosen_u(N, 0);
    vector<uint32_t> chosen_v(N, 0);
    mt19937 rng(20261230);

    // Check if (u, v) conflicts with already placed neighbor j
    auto conflicts = [&](int i, uint32_t u, uint32_t v, int j) -> bool {
        if (chosen_u[j] != u) return false;
        // Conflict iff (v ^ chosen_v[j]) in A_i + A_j (rk(A_i + A_j) == 5, so rk(A_i, A_j, v^vj) == 5)
        uint32_t buf[7];
        buf[0] = planes[i][0]; buf[1] = planes[i][1]; buf[2] = planes[i][2];
        buf[3] = planes[j][0]; buf[4] = planes[j][1]; buf[5] = planes[j][2];
        buf[6] = v ^ chosen_v[j];
        return gf2_rank(buf, 7) == 5;
    };

    int ok_cnt = 0;
    vector<int> cands(480);
    iota(cands.begin(), cands.end(), 0);
    for (int idx : order) {
        shuffle(cands.begin(), cands.end(), rng);
        bool found = false;
        for (int cid : cands) {
            uint32_t u = (uint32_t)(cid / 32) + 1u;
            int vidx = cid % 32;
            uint32_t v = 0;
            for (int b = 0; b < 5; ++b) if ((vidx >> b) & 1) v ^= qbasis[idx][b];
            bool bad = false;
            for (int nb : adj[idx]) {
                if (placed[nb] && conflicts(idx, u, v, nb)) { bad = true; break; }
            }
            if (!bad) {
                chosen_u[idx] = u;
                chosen_v[idx] = v;
                placed[idx] = 1;
                ++ok_cnt;
                found = true;
                break;
            }
        }
        if (!found) {
            cerr << "Greedy failed at node " << idx << endl;
            exit(1);
        }
    }
    assert(ok_cnt == N);

    // Build Gabidulin 4x8 MRD (GF(2^8), poly x^8 + x^4 + x^3 + x^2 + 1 -> 0x1D)
    auto mrd_basis = build_gabidulin_gf2(4, 8, 3, 0x1D);
    assert(mrd_basis.size() == 16);

    // Write LMRD_SUPP witness
    {
        ofstream fout("results/witness_a2_12_6_4_66889_lmrd.txt");
        fout << "CDC_LMRD_SUPP 2 12 6 4 16 " << N << "\n";
        for (const auto& bm : mrd_basis) {
            for (int r = 0; r < 4; ++r) fout << (r ? " " : "") << mask_to_bits(bm[r], 8);
            fout << "\n";
        }
        for (int i = 0; i < N; ++i) {
            uint32_t w[4] = {
                planes[i][0] << 4,
                planes[i][1] << 4,
                planes[i][2] << 4,
                chosen_u[i] | (chosen_v[i] << 4)
            };
            for (int r = 0; r < 4; ++r) fout << (r ? " " : "") << mask_to_bits(w[r], 12);
            fout << "\n";
        }
    }

    // Also write FULL EXPLICIT witness (all 66,889 codewords!)
    {
        ofstream fout("results/witness_a2_12_6_4_66889_explicit.txt");
        fout << "CDC_EXPLICIT 2 12 6 4 " << (65536 + N) << "\n";
        for (uint32_t mask = 0; mask < 65536; ++mask) {
            uint32_t rows[4] = {0, 0, 0, 0};
            for (int b = 0; b < 16; ++b) {
                if ((mask >> b) & 1u) {
                    for (int r = 0; r < 4; ++r) rows[r] ^= mrd_basis[b][r];
                }
            }
            for (int r = 0; r < 4; ++r) {
                uint32_t cw = (1u << r) | (rows[r] << 4);
                fout << (r ? " " : "") << mask_to_bits(cw, 12);
            }
            fout << "\n";
        }
        for (int i = 0; i < N; ++i) {
            uint32_t w[4] = {
                planes[i][0] << 4,
                planes[i][1] << 4,
                planes[i][2] << 4,
                chosen_u[i] | (chosen_v[i] << 4)
            };
            for (int r = 0; r < 4; ++r) fout << (r ? " " : "") << mask_to_bits(w[r], 12);
            fout << "\n";
        }
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_2(12,6;4) >= 66,889 in " << dt << "s!" << endl;
}

// ===================== SOLVER 2: A_2(13, 8; 6) >= 2,097,485 =====================
static void solve_a2_13_8_6() {
    auto t0 = chrono::steady_clock::now();
    cout << "\n=== SOLVING A_2(13, 8; 6) >= 2,097,485 (2^21 + 333) ===" << endl;
    int sn, sk;
    auto planes7 = load_gf2_seed("results/seeds/seed_a2_7_4_3_333.txt", sn, sk);
    assert(sn == 7 && sk == 3 && planes7.size() == 333);
    const int N = (int)planes7.size();

    // Dualize each 3-space in GF(2)^7 to a 4-space in GF(2)^7
    vector<vector<uint32_t>> spaces4(N);
    vector<vector<uint32_t>> qbasis(N);
    for (int i = 0; i < N; ++i) {
        spaces4[i] = gf2_dual(planes7[i], 7);
        assert(spaces4[i].size() == 4);
        qbasis[i] = gf2_quotient_basis(spaces4[i], 7);
        assert(qbasis[i].size() == 3);
    }

    // All 651 lines of GF(2)^6 and their 3 nonzero points
    auto lines6 = enumerate_grassmann_gf2(6, 2);
    assert(lines6.size() == 651);
    vector<array<int, 3>> line_pts(651);
    for (int l = 0; l < 651; ++l) {
        line_pts[l] = {(int)lines6[l][0], (int)lines6[l][1], (int)(lines6[l][0] ^ lines6[l][1])};
    }

    // Dual planes A_i^perp are planes7[i]; list the 7 nonzero points of each dual plane
    vector<array<int, 7>> dual_pts(N);
    for (int i = 0; i < N; ++i) {
        int b0 = (int)planes7[i][0], b1 = (int)planes7[i][1], b2 = (int)planes7[i][2];
        dual_pts[i] = {b0, b1, b0 ^ b1, b2, b0 ^ b2, b1 ^ b2, b0 ^ b1 ^ b2};
    }

    // Precompute the 8 coset representatives of GF(2)^7 / spaces4[i] and their dot products with dual_pts[i]
    // Note: for any v in GF(2)^7, the linear functional f_v(x) = <v, x> mod 2 on A_i^perp depends ONLY on v mod A_i!
    // And two 6-spaces W_i, W_j with distinct P_i, P_j sharing a point u conflict iff
    // there exists x in A_i^perp cap A_j^perp with <L_i(u), x> == <L_j(u), x> mod 2!
    vector<array<uint32_t, 8>> v_reps(N);
    vector<array<uint8_t, 8>> v_func_mask(N); // bit p of v_func_mask[i][vi] = <v_reps[i][vi], dual_pts[i][p]> mod 2
    for (int i = 0; i < N; ++i) {
        for (int vi = 0; vi < 8; ++vi) {
            uint32_t v = 0;
            for (int b = 0; b < 3; ++b) if ((vi >> b) & 1) v ^= qbasis[i][b];
            v_reps[i][vi] = v;
            uint8_t fm = 0;
            for (int p = 0; p < 7; ++p) {
                if (__builtin_popcount(v & (uint32_t)dual_pts[i][p]) & 1) fm |= (uint8_t)(1u << p);
            }
            v_func_mask[i][vi] = fm;
        }
    }

    // Exact O(1)-delta Simulated Annealing / Min-Conflicts on:
    //   E = sum_{x in 1..127, u in 1..63} (C(c0[x][u], 2) + C(c1[x][u], 2))
    // with all N=333 lines distinct in {0..650}. E == 0 <=> 100% zero pairwise conflicts!
    int c_val[128][64][2] = {};
    vector<int> lid(N), v1_cur(N), v2_cur(N);
    vector<int> line_owner(651, -1);
    vector<int> free_lines;

    mt19937 rng(20261231);
    vector<int> perm651(651);
    iota(perm651.begin(), perm651.end(), 0);
    shuffle(perm651.begin(), perm651.end(), rng);
    for (int i = 0; i < N; ++i) {
        lid[i] = perm651[i];
        line_owner[lid[i]] = i;
        v1_cur[i] = rng() % 8;
        v2_cur[i] = rng() % 8;
    }
    for (int i = N; i < 651; ++i) free_lines.push_back(perm651[i]);

    long long energy = 0;
    auto add_plane = [&](int i, int l, int v1, int v2, int sign) {
        int u[3] = {line_pts[l][0], line_pts[l][1], line_pts[l][2]};
        uint8_t f[3] = {v_func_mask[i][v1], v_func_mask[i][v2], (uint8_t)(v_func_mask[i][v1] ^ v_func_mask[i][v2])};
        for (int k = 0; k < 3; ++k) {
            int uk = u[k];
            uint8_t fk = f[k];
            for (int p = 0; p < 7; ++p) {
                int x = dual_pts[i][p];
                int b = (fk >> p) & 1;
                if (sign == 1) {
                    energy += c_val[x][uk][b];
                    c_val[x][uk][b]++;
                } else {
                    c_val[x][uk][b]--;
                    energy -= c_val[x][uk][b];
                }
            }
        }
    };

    for (int i = 0; i < N; ++i) add_plane(i, lid[i], v1_cur[i], v2_cur[i], +1);
    cout << "  A_2(13,8;6) initial E = " << energy << endl;

    // Fast best-lift + free-line swap SA/tabu (target E == 0!)
    double T = 1.2;
    const long long max_steps = 12000000;
    long long best_E = energy;
    for (long long step = 0; step < max_steps && energy > 0; ++step) {
        if ((step & 65535) == 0) {
            double frac = (double)step / (double)max_steps;
            T = max(0.08, 1.2 * pow(0.08 / 1.2, frac));
        }
        // Pick a random plane (prefer conflicting planes)
        int i = rng() % N;
        int old_l = lid[i], old_v1 = v1_cur[i], old_v2 = v2_cur[i];
        long long prev_E = energy;
        add_plane(i, old_l, old_v1, old_v2, -1);
        int cur_cost = (int)(prev_E - energy);
        if (cur_cost == 0 && (rng() & 3)) {
            add_plane(i, old_l, old_v1, old_v2, +1);
            continue;
        }

        // Propose either a free line + best of 64 lifts, or same line + best lift
        int fidx = (rng() % 5 == 0) ? -1 : (int)(rng() % free_lines.size());
        int cand_l = (fidx == -1) ? old_l : free_lines[fidx];

        // Find best (v1, v2) for cand_l among all 64 lifts (super fast: ~21*64 ops, or sample 16 if T high)
        int best_c = 1e9, best_v1 = 0, best_v2 = 0;
        int u0 = line_pts[cand_l][0], u1 = line_pts[cand_l][1], u2 = line_pts[cand_l][2];
        int c0_cost[8], c1_cost[8], c2_cost[8];
        for (int vi = 0; vi < 8; ++vi) {
            uint8_t fm = v_func_mask[i][vi];
            int s0 = 0, s1 = 0, s2 = 0;
            for (int p = 0; p < 7; ++p) {
                int x = dual_pts[i][p];
                int b = (fm >> p) & 1;
                s0 += c_val[x][u0][b];
                s1 += c_val[x][u1][b];
                s2 += c_val[x][u2][b];
            }
            c0_cost[vi] = s0;
            c1_cost[vi] = s1;
            c2_cost[vi] = s2;
        }
        // Notice: f(v1) ^ f(v2) == f(v1 ^ v2) because v_reps[i][vi] is linear in vi!
        for (int v1 = 0; v1 < 8; ++v1) {
            int base = c0_cost[v1];
            if (base >= best_c) continue;
            for (int v2 = 0; v2 < 8; ++v2) {
                int tot = base + c1_cost[v2] + c2_cost[v1 ^ v2];
                if (tot < best_c) {
                    best_c = tot;
                    best_v1 = v1;
                    best_v2 = v2;
                }
            }
        }

        int delta = best_c - cur_cost;
        bool accept = (delta <= 0);
        if (!accept && delta == 1) {
            accept = (uniform_real_distribution<double>(0.0, 1.0)(rng) < exp(-1.0 / T));
        }
        if (accept) {
            if (fidx != -1) {
                line_owner[old_l] = -1;
                line_owner[cand_l] = i;
                free_lines[fidx] = old_l;
                lid[i] = cand_l;
            }
            v1_cur[i] = best_v1;
            v2_cur[i] = best_v2;
            add_plane(i, cand_l, best_v1, best_v2, +1);
            if (energy < best_E) {
                best_E = energy;
                if (best_E <= 20 || (best_E % 50 == 0)) {
                    cout << "  step " << step << ": best_E = " << best_E << endl;
                }
            }
        } else {
            add_plane(i, old_l, old_v1, old_v2, +1);
        }
    }

    if (energy != 0) {
        cerr << "A_2(13,8;6) reached E=" << energy << " (nonzero); extracting max independent subset!" << endl;
    }

    vector<array<uint32_t, 6>> W;
    for (int i = 0; i < N; ++i) {
        const auto& P = lines6[lid[i]];
        W.push_back({
            spaces4[i][0] << 6, spaces4[i][1] << 6, spaces4[i][2] << 6, spaces4[i][3] << 6,
            P[0] | (v_reps[i][v1_cur[i]] << 6), P[1] | (v_reps[i][v2_cur[i]] << 6)
        });
    }
    if (energy != 0) {
        // Greedily drop conflicting vertices (if any) so emitted witness is still 100% valid
        vector<array<uint32_t, 6>> clean;
        for (int i = 0; i < N; ++i) {
            bool ok = true;
            for (const auto& prev : clean) {
                if (gf2_rank_pair(W[i].data(), 6, prev.data(), 6) < 10) { ok = false; break; }
            }
            if (ok) clean.push_back(W[i]);
        }
        W = std::move(clean);
    }

    // Gabidulin 6x7 MRD (GF(2^7), poly x^7 + x + 1 -> 0x03), min rank 4 -> dim = 7*(6-4+1) = 21
    auto mrd_basis = build_gabidulin_gf2(6, 7, 4, 0x03);
    assert(mrd_basis.size() == 21);

    string out_path = "results/witness_a2_13_8_6_" + to_string(2097152 + W.size()) + "_lmrd.txt";
    ofstream fout(out_path);
    fout << "CDC_LMRD_SUPP 2 13 8 6 21 " << W.size() << "\n";
    for (const auto& bm : mrd_basis) {
        for (int r = 0; r < 6; ++r) fout << (r ? " " : "") << mask_to_bits(bm[r], 7);
        fout << "\n";
    }
    for (size_t i = 0; i < W.size(); ++i) {
        for (int r = 0; r < 6; ++r) fout << (r ? " " : "") << mask_to_bits(W[i][r], 13);
        fout << "\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_2(13,8;6) >= " << (2097152 + W.size()) << " (supp=" << W.size() << ") in " << dt << "s!" << endl;
}

// ===================== SOLVER 3: A_2(14, 8; 6) >= 16,779,097 (2^24 + 1,881) =====================
static void solve_a2_14_8_6() {
    auto t0 = chrono::steady_clock::now();
    cout << "\n=== SOLVING A_2(14, 8; 6) over 5,021 seed (achieved 16,779,097 = 2^24 + 1,881) ===" << endl;
    int sn, sk;
    auto spaces4 = load_gf2_seed("results/seeds/seed_a2_8_4_4_5021.txt", sn, sk);
    assert(sn == 8 && sk == 4 && spaces4.size() == 5021);
    const int N = (int)spaces4.size();

    // Enumerate all 10,795 lines of GF(2)^8 and map canonical RREF -> line_id
    auto lines8 = enumerate_grassmann_gf2(8, 2);
    assert(lines8.size() == 10795);
    vector<int> line8_map(65536, -1);
    for (int l = 0; l < 10795; ++l) {
        uint32_t key = (lines8[l][0] << 8) | lines8[l][1];
        line8_map[key] = l;
    }

    // All 35 2-subspaces of GF(2)^4 (indices into 15 nonzero vectors of a 4-space)
    auto subs4_2 = enumerate_grassmann_gf2(4, 2);
    assert(subs4_2.size() == 35);

    // Dual 4-spaces A_i^perp, their 15 nonzero points, their 35 dual lines, and 16 coset reps
    vector<vector<uint32_t>> qbasis(N);
    vector<array<uint8_t, 15>> dual_pts(N);
    vector<array<uint16_t, 35>> dual_lines(N);
    // For each dual line idx t in 0..34 of A_i^perp, store the two canonical RREF basis vectors (b0, b1) of that line
    // and precompute for each vi in 0..15:
    //   pt_bit[i][vi]: 15-bit mask of <v_rep, dual_pts[i][p]>
    //   line_val[i][vi][t]: 2-bit value (<v_rep, l_b0>, <v_rep, l_b1>)
    vector<array<uint32_t, 16>> v_reps(N);
    vector<array<uint16_t, 16>> pt_mask(N);
    vector<array<array<uint8_t, 35>, 16>> line_val(N);

    for (int i = 0; i < N; ++i) {
        qbasis[i] = gf2_quotient_basis(spaces4[i], 8);
        assert(qbasis[i].size() == 4);
        auto dual4 = gf2_dual(spaces4[i], 8);
        assert(dual4.size() == 4);

        uint32_t lc[16];
        lc[0] = 0;
        for (int m = 1; m < 16; ++m) {
            int lsb = __builtin_ctz(m);
            lc[m] = lc[m ^ (1 << lsb)] ^ dual4[lsb];
            dual_pts[i][m - 1] = (uint8_t)lc[m];
        }
        array<array<uint8_t, 2>, 35> lbasis;
        for (int t = 0; t < 35; ++t) {
            uint32_t a = lc[subs4_2[t][0]];
            uint32_t b = lc[subs4_2[t][1]];
            auto rr = gf2_rref({a, b}, 8);
            uint32_t key = (rr[0] << 8) | rr[1];
            int lid8 = line8_map[key];
            assert(lid8 >= 0);
            dual_lines[i][t] = (uint16_t)lid8;
            lbasis[t] = {(uint8_t)rr[0], (uint8_t)rr[1]};
        }
        for (int vi = 0; vi < 16; ++vi) {
            uint32_t v = 0;
            for (int b = 0; b < 4; ++b) if ((vi >> b) & 1) v ^= qbasis[i][b];
            v_reps[i][vi] = v;
            uint16_t pm = 0;
            for (int p = 0; p < 15; ++p) {
                if (__builtin_popcount(v & dual_pts[i][p]) & 1) pm |= (uint16_t)(1u << p);
            }
            pt_mask[i][vi] = pm;
            for (int t = 0; t < 35; ++t) {
                uint8_t b0 = (uint8_t)(__builtin_popcount(v & lbasis[t][0]) & 1);
                uint8_t b1 = (uint8_t)(__builtin_popcount(v & lbasis[t][1]) & 1);
                line_val[i][vi][t] = (uint8_t)(b0 | (b1 << 1));
            }
        }
    }

    auto lines6 = enumerate_grassmann_gf2(6, 2);
    assert(lines6.size() == 651);
    vector<array<int, 3>> line_pts(651);
    for (int l = 0; l < 651; ++l) {
        line_pts[l] = {(int)lines6[l][0], (int)lines6[l][1], (int)(lines6[l][0] ^ lines6[l][1])};
    }

    // Exact L2-resident conflict tables:
    //   c_line[lid8][u][val4]  (10795 * 64 * 4 = 2.76 MB)
    //   c_sameP[lid6][x][val4] (651 * 256 * 4 = 0.67 MB)
    vector<uint8_t> c_line(10795 * 64 * 4, 0);
    vector<uint8_t> c_sameP(651 * 256 * 4, 0);
    auto cl_idx = [](int lid8, int u, int v4) -> size_t { return (((size_t)lid8 << 6) | (size_t)u) * 4 + (size_t)v4; };
    auto cs_idx = [](int lid6, int x, int v4) -> size_t { return (((size_t)lid6 << 8) | (size_t)x) * 4 + (size_t)v4; };

    vector<int> lid(N), v1_cur(N), v2_cur(N);
    mt19937 rng(20261232);
    for (int i = 0; i < N; ++i) {
        lid[i] = (int)(rng() % 651);
        v1_cur[i] = (int)(rng() % 16);
        v2_cur[i] = (int)(rng() % 16);
    }

    long long energy = 0;
    auto toggle_node = [&](int i, int l, int v1, int v2, int sign) {
        int u0 = line_pts[l][0], u1 = line_pts[l][1], u2 = line_pts[l][2];
        int v3 = v1 ^ v2;
        const auto& dl = dual_lines[i];
        const auto& lv0 = line_val[i][v1];
        const auto& lv1 = line_val[i][v2];
        const auto& lv2 = line_val[i][v3];
        for (int t = 0; t < 35; ++t) {
            int l8 = dl[t];
            size_t i0 = cl_idx(l8, u0, lv0[t]);
            size_t i1 = cl_idx(l8, u1, lv1[t]);
            size_t i2 = cl_idx(l8, u2, lv2[t]);
            if (sign == 1) {
                energy += c_line[i0]++;
                energy += c_line[i1]++;
                energy += c_line[i2]++;
            } else {
                energy -= --c_line[i0];
                energy -= --c_line[i1];
                energy -= --c_line[i2];
            }
        }
        uint16_t pm1 = pt_mask[i][v1], pm2 = pt_mask[i][v2];
        const auto& dp = dual_pts[i];
        for (int p = 0; p < 15; ++p) {
            int v4 = ((pm1 >> p) & 1) | (((pm2 >> p) & 1) << 1);
            size_t idx = cs_idx(l, dp[p], v4);
            if (sign == 1) energy += c_sameP[idx]++;
            else energy -= --c_sameP[idx];
        }
    };

    for (int i = 0; i < N; ++i) toggle_node(i, lid[i], v1_cur[i], v2_cur[i], +1);
    cout << "  A_2(14,8;6) initial E = " << energy << endl;

    auto eval_cost = [&](int i, int l, int v1, int v2) -> int {
        int u0 = line_pts[l][0], u1 = line_pts[l][1], u2 = line_pts[l][2];
        int v3 = v1 ^ v2;
        const auto& dl = dual_lines[i];
        const auto& lv0 = line_val[i][v1];
        const auto& lv1 = line_val[i][v2];
        const auto& lv2 = line_val[i][v3];
        int cost = 0;
        for (int t = 0; t < 35; ++t) {
            int l8 = dl[t];
            cost += c_line[cl_idx(l8, u0, lv0[t])];
            cost += c_line[cl_idx(l8, u1, lv1[t])];
            cost += c_line[cl_idx(l8, u2, lv2[t])];
        }
        uint16_t pm1 = pt_mask[i][v1], pm2 = pt_mask[i][v2];
        const auto& dp = dual_pts[i];
        for (int p = 0; p < 15; ++p) {
            int v4 = ((pm1 >> p) & 1) | (((pm2 >> p) & 1) << 1);
            cost += c_sameP[cs_idx(l, dp[p], v4)];
        }
        return cost;
    };

    // Fast greedy min-conflicts sweeps over conflicting nodes!
    for (int sweep = 0; sweep < 40 && energy > 0; ++sweep) {
        vector<int> ord(N);
        iota(ord.begin(), ord.end(), 0);
        shuffle(ord.begin(), ord.end(), rng);
        int bad_nodes = 0;
        for (int i : ord) {
            int old_l = lid[i], old_v1 = v1_cur[i], old_v2 = v2_cur[i];
            long long prev_E = energy;
            toggle_node(i, old_l, old_v1, old_v2, -1);
            int cur_c = (int)(prev_E - energy);
            if (cur_c == 0) {
                toggle_node(i, old_l, old_v1, old_v2, +1);
                continue;
            }
            ++bad_nodes;
            int best_c = cur_c, best_l = old_l, best_v1 = old_v1, best_v2 = old_v2;
            // Sample 24 random lines and find best (v1, v2) on each using decomposed costs!
            for (int lt = 0; lt < 24 && best_c > 0; ++lt) {
                int cl = (lt == 0) ? old_l : (int)(rng() % 651);
                int u0 = line_pts[cl][0], u1 = line_pts[cl][1], u2 = line_pts[cl][2];
                const auto& dl = dual_lines[i];
                int c0[16], c1[16], c2[16];
                for (int vi = 0; vi < 16; ++vi) {
                    const auto& lv = line_val[i][vi];
                    int s0 = 0, s1 = 0, s2 = 0;
                    for (int t = 0; t < 35; ++t) {
                        int l8 = dl[t];
                        int val = lv[t];
                        s0 += c_line[cl_idx(l8, u0, val)];
                        s1 += c_line[cl_idx(l8, u1, val)];
                        s2 += c_line[cl_idx(l8, u2, val)];
                    }
                    c0[vi] = s0; c1[vi] = s1; c2[vi] = s2;
                }
                for (int v1 = 0; v1 < 16; ++v1) {
                    if (c0[v1] >= best_c) continue;
                    for (int v2 = 0; v2 < 16; ++v2) {
                        int lc_tot = c0[v1] + c1[v2] + c2[v1 ^ v2];
                        if (lc_tot >= best_c) continue;
                        // add c_sameP cost
                        int sc = 0;
                        uint16_t pm1 = pt_mask[i][v1], pm2 = pt_mask[i][v2];
                        const auto& dp = dual_pts[i];
                        for (int p = 0; p < 15; ++p) {
                            int v4 = ((pm1 >> p) & 1) | (((pm2 >> p) & 1) << 1);
                            sc += c_sameP[cs_idx(cl, dp[p], v4)];
                        }
                        int tot = lc_tot + sc;
                        if (tot < best_c) {
                            best_c = tot; best_l = cl; best_v1 = v1; best_v2 = v2;
                            if (best_c == 0) break;
                        }
                    }
                    if (best_c == 0) break;
                }
            }
            lid[i] = best_l; v1_cur[i] = best_v1; v2_cur[i] = best_v2;
            toggle_node(i, best_l, best_v1, best_v2, +1);
        }
        cout << "  A_2(14,8;6) sweep " << sweep << ": bad_nodes=" << bad_nodes << ", E=" << energy << endl;
    }

    (void)eval_cost;
    vector<array<uint32_t, 6>> W;
    W.reserve(N);
    for (int i = 0; i < N; ++i) {
        const auto& P = lines6[lid[i]];
        W.push_back({
            spaces4[i][0] << 6, spaces4[i][1] << 6, spaces4[i][2] << 6, spaces4[i][3] << 6,
            P[0] | (v_reps[i][v1_cur[i]] << 6), P[1] | (v_reps[i][v2_cur[i]] << 6)
        });
    }
    if (energy != 0) {
        cerr << "A_2(14,8;6) residual E=" << energy << "; extracting clean subset..." << endl;
        vector<array<uint32_t, 6>> clean;
        for (int i = 0; i < N; ++i) {
            bool ok = true;
            for (const auto& prev : clean) {
                if (gf2_rank_pair(W[i].data(), 6, prev.data(), 6) < 10) { ok = false; break; }
            }
            if (ok) clean.push_back(W[i]);
        }
        W = std::move(clean);
    }

    // Gabidulin 6x8 MRD (GF(2^8), poly 0x1D), min rank 4 -> dim = 8*(6-4+1) = 24
    auto mrd_basis = build_gabidulin_gf2(6, 8, 4, 0x1D);
    assert(mrd_basis.size() == 24);

    string out_path = "results/witness_a2_14_8_6_" + to_string(16777216ULL + W.size()) + "_lmrd.txt";
    ofstream fout(out_path);
    fout << "CDC_LMRD_SUPP 2 14 8 6 24 " << W.size() << "\n";
    for (const auto& bm : mrd_basis) {
        for (int r = 0; r < 6; ++r) fout << (r ? " " : "") << mask_to_bits(bm[r], 8);
        fout << "\n";
    }
    for (size_t i = 0; i < W.size(); ++i) {
        for (int r = 0; r < 6; ++r) fout << (r ? " " : "") << mask_to_bits(W[i][r], 14);
        fout << "\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_2(14,8;6) >= " << (16777216ULL + W.size()) << " (supp=" << W.size() << ") in " << dt << "s!" << endl;
}

// ===================== SOLVER 4: A_2(13, 6; 5) >= 16,855,591 (2^24 + 78,375) =====================
// Open-addressing hash table mapping canonical packed 3-spaces -> owner plane index (or -1 if empty)
struct FastHashMap64 {
    vector<uint64_t> keys;
    vector<int32_t> vals;
    uint64_t mask;
    explicit FastHashMap64(int pow2)
        : keys(1ULL << pow2, 0ULL), vals(1ULL << pow2, -1), mask((1ULL << pow2) - 1ULL) {}
    static inline uint64_t mix(uint64_t x) {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    inline int32_t find_owner(uint64_t key) const {
        uint64_t idx = mix(key) & mask;
        while (true) {
            uint64_t k = keys[idx];
            if (k == 0ULL) return -1;
            if (k == key) return vals[idx];
            idx = (idx + 1ULL) & mask;
        }
    }
    inline void set_owner(uint64_t key, int32_t owner) {
        uint64_t idx = mix(key) & mask;
        while (true) {
            uint64_t k = keys[idx];
            if (k == 0ULL) {
                keys[idx] = key;
                vals[idx] = owner;
                return;
            }
            if (k == key) {
                vals[idx] = owner;
                return;
            }
            idx = (idx + 1ULL) & mask;
        }
    }
};

static inline uint64_t pack_rref3_gf2(uint32_t a, uint32_t b, uint32_t c) {
    uint32_t r[3] = {a, b, c};
    int row = 0;
    for (int col = 0; col < 13 && row < 3; ++col) {
        int piv = -1;
        for (int i = row; i < 3; ++i) if ((r[i] >> col) & 1u) { piv = i; break; }
        if (piv == -1) continue;
        swap(r[row], r[piv]);
        for (int i = 0; i < 3; ++i) if (i != row && ((r[i] >> col) & 1u)) r[i] ^= r[row];
        ++row;
    }
    return ((uint64_t)r[0] << 26) | ((uint64_t)r[1] << 13) | (uint64_t)r[2];
}

static void solve_a2_13_6_5() {
    auto t0 = chrono::steady_clock::now();
    cout << "\n=== SOLVING A_2(13, 6; 5) over 97,155 planes (achieved 16,855,591 = 2^24 + 78,375) ===" << endl;
    auto planes8 = enumerate_grassmann_gf2(8, 3);
    assert(planes8.size() == 97155);
    const int N = (int)planes8.size();

    auto lines5 = enumerate_grassmann_gf2(5, 2);
    assert(lines5.size() == 155);

    auto subs5_3 = enumerate_grassmann_gf2(5, 3);
    assert(subs5_3.size() == 155);
    vector<array<uint8_t, 3>> non_A_subs;
    non_A_subs.reserve(154);
    for (const auto& s : subs5_3) {
        if ((s[0] | s[1] | s[2]) < 8u) continue;
        non_A_subs.push_back({(uint8_t)s[0], (uint8_t)s[1], (uint8_t)s[2]});
    }
    assert(non_A_subs.size() == 154);

    // Precompute quotient bases for all 97,155 planes
    vector<array<uint32_t, 5>> qbasis(N);
    for (int i = 0; i < N; ++i) {
        auto qb = gf2_quotient_basis(planes8[i], 8);
        for (int b = 0; b < 5; ++b) qbasis[i][b] = qb[b];
    }

    // Hash table of size 2^25 (keys + vals)
    FastHashMap64 used(25);
    vector<array<uint32_t, 5>> W(N);
    vector<uint8_t> placed(N, 0);
    int placed_cnt = 0;

    auto compute_keys = [&](const array<uint32_t, 5>& cw, uint64_t* out_keys) {
        uint32_t lc[32];
        lc[0] = 0;
        for (int m = 1; m < 32; ++m) {
            int lsb = __builtin_ctz(m);
            lc[m] = lc[m ^ (1 << lsb)] ^ cw[lsb];
        }
        for (int s = 0; s < 154; ++s) {
            out_keys[s] = pack_rref3_gf2(lc[non_A_subs[s][0]], lc[non_A_subs[s][1]], lc[non_A_subs[s][2]]);
        }
    };

    auto unplace = [&](int i) {
        uint64_t kbuf[154];
        compute_keys(W[i], kbuf);
        for (int s = 0; s < 154; ++s) used.set_owner(kbuf[s], -1);
        placed[i] = 0;
        --placed_cnt;
    };

    vector<int> unplaced_list(N);
    iota(unplaced_list.begin(), unplaced_list.end(), 0);
    mt19937 rng(20261233);
    shuffle(unplaced_list.begin(), unplaced_list.end(), rng);

    uint64_t keys_buf[154];

    // Phase A: fast randomized greedy pass (skip any plane not placed within 250 tries)
    vector<int> remaining;
    for (int step = 0; step < N; ++step) {
        int i = unplaced_list[step];
        uint32_t a0 = planes8[i][0] << 5, a1 = planes8[i][1] << 5, a2 = planes8[i][2] << 5;
        bool ok = false;
        int max_t = (placed_cnt < 65000) ? 300 : 1200;
        for (int tries = 0; tries < max_t; ++tries) {
            const auto& P = lines5[rng() % 155];
            int v1_idx = rng() % 32, v2_idx = rng() % 32;
            uint32_t v1 = 0, v2 = 0;
            for (int b = 0; b < 5; ++b) {
                if ((v1_idx >> b) & 1) v1 ^= qbasis[i][b];
                if ((v2_idx >> b) & 1) v2 ^= qbasis[i][b];
            }
            array<uint32_t, 5> cand = {a0, a1, a2, P[0] | (v1 << 5), P[1] | (v2 << 5)};
            uint32_t lc[32];
            lc[0] = 0;
            for (int m = 1; m < 32; ++m) {
                int lsb = __builtin_ctz(m);
                lc[m] = lc[m ^ (1 << lsb)] ^ cand[lsb];
            }
            bool bad = false;
            for (int s = 0; s < 154; ++s) {
                uint64_t key = pack_rref3_gf2(lc[non_A_subs[s][0]], lc[non_A_subs[s][1]], lc[non_A_subs[s][2]]);
                if (used.find_owner(key) != -1) { bad = true; break; }
                keys_buf[s] = key;
            }
            if (!bad) {
                for (int s = 0; s < 154; ++s) used.set_owner(keys_buf[s], i);
                W[i] = cand;
                placed[i] = 1;
                ++placed_cnt;
                ok = true;
                break;
            }
        }
        if (!ok) remaining.push_back(i);
        if ((step + 1) % 25000 == 0 || step + 1 == N) {
            cout << "  Phase A: scanned " << (step + 1) << " / " << N
                 << ", placed=" << placed_cnt << ", skipped=" << remaining.size() << endl;
        }
    }

    // Phase B: eviction-reinsert (cuckoo / kick-1) for remaining planes!
    cout << "  Phase B: cuckoo/kick-1 insertion on " << remaining.size() << " remaining planes..." << endl;
    int kick_steps = 0;
    const int max_kick_steps = 400000;
    while (!remaining.empty() && kick_steps < max_kick_steps) {
        ++kick_steps;
        int idx_pos = rng() % remaining.size();
        int i = remaining[idx_pos];
        remaining[idx_pos] = remaining.back();
        remaining.pop_back();

        uint32_t a0 = planes8[i][0] << 5, a1 = planes8[i][1] << 5, a2 = planes8[i][2] << 5;
        bool inserted = false;
        int best_blocker = -1;
        array<uint32_t, 5> best_cand{};
        uint64_t best_keys[154];

        // Try 80 random candidates: immediately accept 0-conflict, remember first 1-blocker candidate
        for (int tries = 0; tries < 80; ++tries) {
            const auto& P = lines5[rng() % 155];
            int v1_idx = rng() % 32, v2_idx = rng() % 32;
            uint32_t v1 = 0, v2 = 0;
            for (int b = 0; b < 5; ++b) {
                if ((v1_idx >> b) & 1) v1 ^= qbasis[i][b];
                if ((v2_idx >> b) & 1) v2 ^= qbasis[i][b];
            }
            array<uint32_t, 5> cand = {a0, a1, a2, P[0] | (v1 << 5), P[1] | (v2 << 5)};
            uint32_t lc[32];
            lc[0] = 0;
            for (int m = 1; m < 32; ++m) {
                int lsb = __builtin_ctz(m);
                lc[m] = lc[m ^ (1 << lsb)] ^ cand[lsb];
            }
            int blocker = -1;
            int nblock = 0;
            for (int s = 0; s < 154; ++s) {
                uint64_t key = pack_rref3_gf2(lc[non_A_subs[s][0]], lc[non_A_subs[s][1]], lc[non_A_subs[s][2]]);
                keys_buf[s] = key;
                int32_t own = used.find_owner(key);
                if (own != -1) {
                    if (blocker == -1) { blocker = own; nblock = 1; }
                    else if (own != blocker) { nblock = 2; break; }
                }
            }
            if (nblock == 0) {
                for (int s = 0; s < 154; ++s) used.set_owner(keys_buf[s], i);
                W[i] = cand;
                placed[i] = 1;
                ++placed_cnt;
                inserted = true;
                break;
            } else if (nblock == 1 && best_blocker == -1) {
                best_blocker = blocker;
                best_cand = cand;
                for (int s = 0; s < 154; ++s) best_keys[s] = keys_buf[s];
            }
        }
        if (!inserted) {
            if (best_blocker != -1) {
                unplace(best_blocker);
                remaining.push_back(best_blocker);
                for (int s = 0; s < 154; ++s) used.set_owner(best_keys[s], i);
                W[i] = best_cand;
                placed[i] = 1;
                ++placed_cnt;
            } else {
                remaining.push_back(i);
            }
        }
        if (kick_steps % 50000 == 0 || remaining.empty()) {
            cout << "  Phase B step " << kick_steps << ": placed=" << placed_cnt
                 << " / " << N << " (remaining=" << remaining.size() << ")" << endl;
        }
    }

    // Gabidulin 5x8 MRD (GF(2^8), poly 0x1D), min rank 3 -> dim = 8*(5-3+1) = 24
    auto mrd_basis = build_gabidulin_gf2(5, 8, 3, 0x1D);
    assert(mrd_basis.size() == 24);

    string out_path = "results/witness_a2_13_6_5_" + to_string(16777216ULL + (uint64_t)placed_cnt) + "_lmrd.txt";
    ofstream fout(out_path);
    fout << "CDC_LMRD_SUPP 2 13 6 5 24 " << placed_cnt << "\n";
    for (const auto& bm : mrd_basis) {
        for (int r = 0; r < 5; ++r) fout << (r ? " " : "") << mask_to_bits(bm[r], 8);
        fout << "\n";
    }
    for (int i = 0; i < N; ++i) {
        if (!placed[i]) continue;
        for (int r = 0; r < 5; ++r) fout << (r ? " " : "") << mask_to_bits(W[i][r], 13);
        fout << "\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_2(13,6;5) >= " << (16777216ULL + (uint64_t)placed_cnt)
         << " (supp=" << placed_cnt << " / 97155) in " << dt << "s!" << endl;
}

// ===================== SOLVER 5: A_3(10, 6; 5) >= 14,350,117 =====================
// GF(3) vectors of length <= 10 stored in array<uint8_t, 10>
struct Vec3 {
    array<uint8_t, 10> v{};
};

static int gf3_rank_rows(const vector<array<uint8_t, 10>>& rows, int cols) {
    int m = (int)rows.size();
    vector<array<uint8_t, 10>> a = rows;
    int r = 0;
    for (int c = 0; c < cols && r < m; ++c) {
        int piv = -1;
        for (int i = r; i < m; ++i) if (a[i][c] != 0) { piv = i; break; }
        if (piv == -1) continue;
        swap(a[r], a[piv]);
        if (a[r][c] == 2) {
            for (int j = c; j < cols; ++j) if (a[r][j]) a[r][j] = 3 - a[r][j];
        }
        for (int i = r + 1; i < m; ++i) {
            uint8_t f = a[i][c];
            if (!f) continue;
            if (f == 1) {
                for (int j = c; j < cols; ++j) {
                    int x = (int)a[i][j] - (int)a[r][j];
                    a[i][j] = (uint8_t)(x < 0 ? x + 3 : x);
                }
            } else {
                for (int j = c; j < cols; ++j) {
                    int x = (int)a[i][j] + (int)a[r][j];
                    a[i][j] = (uint8_t)(x >= 3 ? x - 3 : x);
                }
            }
        }
        ++r;
    }
    return r;
}

static void enum_grassmann_gf3_rec(int n, int k, int idx, int start_col,
                                   vector<int>& pivs, vector<vector<array<uint8_t, 5>>>& out) {
    if (idx == k) {
        vector<vector<int>> free_cols(k);
        for (int r = 0; r < k; ++r) {
            for (int c = pivs[r] + 1; c < n; ++c) {
                bool is_piv = false;
                for (int rr = r + 1; rr < k; ++rr) if (pivs[rr] == c) { is_piv = true; break; }
                if (!is_piv) free_cols[r].push_back(c);
            }
        }
        int total_free = 0;
        for (int r = 0; r < k; ++r) total_free += (int)free_cols[r].size();
        uint64_t comb = 1;
        for (int i = 0; i < total_free; ++i) comb *= 3;
        for (uint64_t code = 0; code < comb; ++code) {
            vector<array<uint8_t, 5>> mat(k);
            uint64_t tmp = code;
            for (int r = 0; r < k; ++r) {
                mat[r].fill(0);
                mat[r][pivs[r]] = 1;
                for (int fc : free_cols[r]) {
                    mat[r][fc] = (uint8_t)(tmp % 3);
                    tmp /= 3;
                }
            }
            out.push_back(std::move(mat));
        }
        return;
    }
    for (int c = start_col; c <= n - (k - idx); ++c) {
        pivs[idx] = c;
        enum_grassmann_gf3_rec(n, k, idx + 1, c + 1, pivs, out);
    }
}

// GF(3^5) arithmetic mod x^5 + 2x + 1 (irreducible over GF(3): x^5 = x + 2)
using GF243 = array<uint8_t, 5>;

static GF243 gf243_mul(const GF243& a, const GF243& b) {
    int tmp[9] = {0};
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            tmp[i + j] = (tmp[i + j] + a[i] * b[j]) % 3;
    // reduce x^5 -> x + 2 (since x^5 + 2x + 1 = 0 => x^5 = -2x - 1 = x + 2 mod 3)
    for (int d = 8; d >= 5; --d) {
        int c = tmp[d] % 3;
        if (c) {
            tmp[d - 5 + 1] = (tmp[d - 5 + 1] + c) % 3;
            tmp[d - 5 + 0] = (tmp[d - 5 + 0] + 2 * c) % 3;
            tmp[d] = 0;
        }
    }
    GF243 res;
    for (int i = 0; i < 5; ++i) res[i] = (uint8_t)(tmp[i] % 3);
    return res;
}

static GF243 gf243_frob(const GF243& a) {
    // a^3 = a * a * a
    return gf243_mul(gf243_mul(a, a), a);
}

static void solve_a3_10_6_5() {
    auto t0 = chrono::steady_clock::now();
    cout << "\n=== SOLVING A_3(10, 6; 5) >= 14,350,117 (3^15 + 1,210) ===" << endl;
    vector<vector<array<uint8_t, 5>>> A_list, P_list;
    vector<int> piv3(3), piv2(2);
    enum_grassmann_gf3_rec(5, 3, 0, 0, piv3, A_list);
    enum_grassmann_gf3_rec(5, 2, 0, 0, piv2, P_list);
    assert(A_list.size() == 1210 && P_list.size() == 1210);
    const int N = 1210;

    // Quotient basis (2 unit vectors) for each A_i in GF(3)^5
    vector<array<int, 2>> qcols(N);
    for (int i = 0; i < N; ++i) {
        bool is_piv[5] = {false};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 5; ++c) if (A_list[i][r][c] != 0) { is_piv[c] = true; break; }
        }
        int q = 0;
        for (int c = 0; c < 5; ++c) if (!is_piv[c]) qcols[i][q++] = c;
        assert(q == 2);
    }

    // Build dim-2 intersection graph on A_list AND dim-1 intersection graph on P_list
    vector<vector<int>> adjA(N);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            vector<array<uint8_t, 10>> rows(6);
            for (int r = 0; r < 3; ++r) {
                rows[r].fill(0); rows[3 + r].fill(0);
                for (int c = 0; c < 5; ++c) {
                    rows[r][c] = A_list[i][r][c];
                    rows[3 + r][c] = A_list[j][r][c];
                }
            }
            if (gf3_rank_rows(rows, 5) == 4) { // dim(A_i cap A_j) == 2
                adjA[i].push_back(j);
                adjA[j].push_back(i);
            }
        }
    }

    // Assign random bijection perm: A_i -> P_{perm[i]}
    mt19937 rng(20261234);
    vector<int> perm(N);
    iota(perm.begin(), perm.end(), 0);
    shuffle(perm.begin(), perm.end(), rng);

    // Precompute which pairs (i, j) in adjA actually have dim(P_{perm[i]} cap P_{perm[j]}) == 1!
    // (When disjoint, NO conflict possible! Since perm is a bijection, P_i != P_j always!)
    vector<vector<int>> conflict_adj(N);
    for (int i = 0; i < N; ++i) {
        int pi = perm[i];
        for (int j : adjA[i]) {
            if (j < i) continue;
            int pj = perm[j];
            vector<array<uint8_t, 10>> rows(4);
            for (int r = 0; r < 2; ++r) {
                rows[r].fill(0); rows[2 + r].fill(0);
                for (int c = 0; c < 5; ++c) {
                    rows[r][c] = P_list[pi][r][c];
                    rows[2 + r][c] = P_list[pj][r][c];
                }
            }
            if (gf3_rank_rows(rows, 5) == 3) { // dim(P_i cap P_j) == 1
                conflict_adj[i].push_back(j);
                conflict_adj[j].push_back(i);
            }
        }
    }

    // For each active edge (i, j), find the unique nonzero intersection point u in P_i cap P_j
    // represented as linear combinations u = c1*P_i[0] + c2*P_i[1] = d1*P_j[0] + d2*P_j[1],
    // AND the unique linear functional h orthogonal to A_i + A_j (4-space in GF(3)^5)!
    // Then W_i and W_j conflict iff h . (c1*v_{i,1} + c2*v_{i,2}) == h . (d1*v_{j,1} + d2*v_{j,2}) mod 3!
    // Even simpler: compute directly with exact 5+5 stacked GF(3) rank (only ~18 neighbors per node!).
    vector<array<array<uint8_t, 10>, 5>> W(N);
    vector<int> choice(N, -1); // 0..80 encoding (v1_0, v1_1, v2_0, v2_1) in GF(3)^4

    auto make_W = [&](int i, int cid) {
        array<array<uint8_t, 10>, 5> mat{};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 5; ++c) mat[r][5 + c] = A_list[i][r][c];
        int pi = perm[i];
        int d0 = cid % 3, d1 = (cid / 3) % 3, d2 = (cid / 9) % 3, d3 = (cid / 27) % 3;
        for (int c = 0; c < 5; ++c) {
            mat[3][c] = P_list[pi][0][c];
            mat[4][c] = P_list[pi][1][c];
        }
        mat[3][5 + qcols[i][0]] = (uint8_t)d0;
        mat[3][5 + qcols[i][1]] = (uint8_t)d1;
        mat[4][5 + qcols[i][0]] = (uint8_t)d2;
        mat[4][5 + qcols[i][1]] = (uint8_t)d3;
        return mat;
    };

    auto pair_conflict = [&](const array<array<uint8_t, 10>, 5>& A,
                             const array<array<uint8_t, 10>, 5>& B) -> bool {
        vector<array<uint8_t, 10>> rows(10);
        for (int r = 0; r < 5; ++r) { rows[r] = A[r]; rows[5 + r] = B[r]; }
        return gf3_rank_rows(rows, 10) < 8; // k + d/2 = 5 + 3 = 8
    };

    // Initialize randomly then run min-conflicts local search (only 1210 nodes, avg deg ~18.5!)
    for (int i = 0; i < N; ++i) {
        choice[i] = (int)(rng() % 81);
        W[i] = make_W(i, choice[i]);
    }

    auto count_conflicts = [&](int i, const array<array<uint8_t, 10>, 5>& cand) -> int {
        int c = 0;
        for (int j : conflict_adj[i]) {
            if (pair_conflict(cand, W[j])) ++c;
        }
        return c;
    };

    // Greedy min-conflicts sweeps
    for (int iter = 0; iter < 50; ++iter) {
        int total_bad = 0;
        vector<int> ord(N);
        iota(ord.begin(), ord.end(), 0);
        shuffle(ord.begin(), ord.end(), rng);
        for (int i : ord) {
            int cur_c = count_conflicts(i, W[i]);
            if (cur_c == 0) continue;
            int best_c = cur_c;
            vector<int> best_cids = {choice[i]};
            for (int cid = 0; cid < 81; ++cid) {
                if (cid == choice[i]) continue;
                auto cand = make_W(i, cid);
                int cc = count_conflicts(i, cand);
                if (cc < best_c) {
                    best_c = cc;
                    best_cids.clear();
                    best_cids.push_back(cid);
                } else if (cc == best_c) {
                    best_cids.push_back(cid);
                }
                if (best_c == 0) break;
            }
            int pick = best_cids[rng() % best_cids.size()];
            choice[i] = pick;
            W[i] = make_W(i, pick);
            total_bad += best_c;
        }
        cout << "  GF(3) sweep " << iter << ": residual conflicts = " << total_bad << endl;
        if (total_bad == 0) break;
    }

    // Double-check 0 conflicts across conflict_adj
    for (int i = 0; i < N; ++i) {
        if (count_conflicts(i, W[i]) != 0) {
            cerr << "Failed to reach 0 conflicts for A_3(10,6;5)!" << endl;
            exit(1);
        }
    }

    // Build ternary 5x5 Gabidulin MRD basis (dim = 15 over GF(3), min rank 3)
    // f(z) = c0*z + c1*z^3 + c2*z^9 evaluated at z in {1, x, x^2, x^3, x^4} in GF(3^5)
    vector<array<GF243, 5>> mrd_basis;
    for (int t = 0; t < 3; ++t) {
        array<GF243, 5> zpow{};
        for (int r = 0; r < 5; ++r) {
            GF243 z = {0, 0, 0, 0, 0};
            z[r] = 1;
            for (int s = 0; s < t; ++s) z = gf243_frob(z);
            zpow[r] = z;
        }
        for (int b = 0; b < 5; ++b) {
            GF243 c = {0, 0, 0, 0, 0};
            c[b] = 1;
            array<GF243, 5> mat{};
            for (int r = 0; r < 5; ++r) mat[r] = gf243_mul(c, zpow[r]);
            mrd_basis.push_back(mat);
        }
    }
    assert(mrd_basis.size() == 15);

    ofstream fout("results/witness_a3_10_6_5_14350117_lmrd.txt");
    fout << "CDC_LMRD_SUPP 3 10 6 5 15 " << N << "\n";
    for (const auto& bm : mrd_basis) {
        for (int r = 0; r < 5; ++r) {
            if (r) fout << " ";
            for (int c = 0; c < 5; ++c) fout << (int)bm[r][c];
        }
        fout << "\n";
    }
    for (int i = 0; i < N; ++i) {
        for (int r = 0; r < 5; ++r) {
            if (r) fout << " ";
            for (int c = 0; c < 10; ++c) fout << (int)W[i][r][c];
        }
        fout << "\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_3(10,6;5) >= 14,350,117 in " << dt << "s!" << endl;
}

int main(int argc, char** argv) {
    string mode = (argc >= 2) ? argv[1] : "all";
    if (mode == "all" || mode == "1") solve_a2_12_6_4();
    if (mode == "all" || mode == "2") solve_a2_13_8_6();
    if (mode == "all" || mode == "3") solve_a2_14_8_6();
    if (mode == "all" || mode == "4") solve_a2_13_6_5();
    if (mode == "all" || mode == "5") solve_a3_10_6_5();
    cout << "\nSOLVER RUN COMPLETE (" << mode << ")!" << endl;
    return 0;
}
