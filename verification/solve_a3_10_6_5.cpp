// Ultra-fast L1-cache Simulated Annealing bijection-swap solver for A_3(10, 6; 5) >= 14,350,117
// Saturates the exact ternary LMRD ceiling (Etzion-Silberstein 2013 Thm. 10 / Heinlein 2019 Prop. 1 / Kurz 2026 Thm. 4.30):
//   3^15 + [5 choose 3]_3 = 14,348,907 + 1,210 = 14,350,117
// Compile: clang++ -O3 -std=c++20 -Wall -Wextra verification/solve_a3_10_6_5.cpp -o solve_a3_10_6_5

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
#include <vector>

using namespace std;

using Vec5 = array<uint8_t, 5>;

// Canonical projective point in PG(4, 3): first nonzero entry scaled to 1 -> map to 0..120
static vector<Vec5> all_pg43_points;
static int vec5_to_pid[243];

static int encode_vec5(const Vec5& v) {
    return v[0] + 3 * (v[1] + 3 * (v[2] + 3 * (v[3] + 3 * v[4])));
}

static void init_pg43() {
    fill(begin(vec5_to_pid), end(vec5_to_pid), -1);
    for (int code = 1; code < 243; ++code) {
        Vec5 v{};
        int t = code;
        for (int i = 0; i < 5; ++i) { v[i] = (uint8_t)(t % 3); t /= 3; }
        int first = 0;
        while (v[first] == 0) ++first;
        if (v[first] == 1) {
            int pid = (int)all_pg43_points.size();
            all_pg43_points.push_back(v);
            vec5_to_pid[code] = pid;
            // also map 2*v to same pid
            Vec5 v2{};
            for (int i = 0; i < 5; ++i) v2[i] = (uint8_t)((2 * v[i]) % 3);
            vec5_to_pid[encode_vec5(v2)] = pid;
        }
    }
    assert(all_pg43_points.size() == 121);
}

static void enum_grassmann_gf3_rec(int n, int k, int idx, int start_col,
                                   vector<int>& pivs, vector<vector<Vec5>>& out) {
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
            vector<Vec5> mat(k);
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

static inline uint8_t dot3(const Vec5& a, const Vec5& b) {
    int s = 0;
    for (int i = 0; i < 5; ++i) s += a[i] * b[i];
    return (uint8_t)(s % 3);
}

// GF(3^5) mod x^5 + 2x + 1 (x^5 = x + 2)
static Vec5 gf243_mul(const Vec5& a, const Vec5& b) {
    int tmp[9] = {0};
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 5; ++j)
            tmp[i + j] = (tmp[i + j] + a[i] * b[j]) % 3;
    for (int d = 8; d >= 5; --d) {
        int c = tmp[d] % 3;
        if (c) {
            tmp[d - 5 + 1] = (tmp[d - 5 + 1] + c) % 3;
            tmp[d - 5 + 0] = (tmp[d - 5 + 0] + 2 * c) % 3;
            tmp[d] = 0;
        }
    }
    Vec5 res{};
    for (int i = 0; i < 5; ++i) res[i] = (uint8_t)(tmp[i] % 3);
    return res;
}

static Vec5 gf243_frob(const Vec5& a) {
    return gf243_mul(gf243_mul(a, a), a);
}

int main() {
    auto t0 = chrono::steady_clock::now();
    init_pg43();

    vector<vector<Vec5>> A_list, P_list;
    vector<int> piv3(3), piv2(2);
    enum_grassmann_gf3_rec(5, 3, 0, 0, piv3, A_list);
    enum_grassmann_gf3_rec(5, 2, 0, 0, piv2, P_list);
    const int N = 1210;
    assert((int)A_list.size() == N && (int)P_list.size() == N);

    // For each P_j (2-space), find its 4 projective points u_0..u_3 AND the exact scaling factor
    // so that u_k = alpha_k * (c0 * P[0] + c1 * P[1]) is the canonical PG(4,3) point!
    // Specifically, for the 4 linear combinations (1,0), (0,1), (1,1), (1,2) of (P[0], P[1]):
    // let s_k in {1, 2} be the unique scalar such that s_k * (c0*P[0] + c1*P[1]) is the canonical PG(4,3) point u_k!
    // Then L(u_k) = s_k * (c0*v1 + c1*v2) mod A_i!
    struct LineInfo {
        int u[4];        // canonical PG(4,3) point IDs
        uint8_t c0[4];   // coeff of v1 in L(u_k) (already multiplied by s_k mod 3)
        uint8_t c1[4];   // coeff of v2 in L(u_k) (already multiplied by s_k mod 3)
    };
    vector<LineInfo> Linfo(N);
    const int comb4[4][2] = {{1, 0}, {0, 1}, {1, 1}, {1, 2}};
    for (int j = 0; j < N; ++j) {
        for (int k = 0; k < 4; ++k) {
            Vec5 w{};
            for (int c = 0; c < 5; ++c)
                w[c] = (uint8_t)((comb4[k][0] * P_list[j][0][c] + comb4[k][1] * P_list[j][1][c]) % 3);
            int first = 0;
            while (w[first] == 0) ++first;
            uint8_t s = (w[first] == 1) ? 1 : 2;
            int pid = vec5_to_pid[encode_vec5(w)];
            assert(pid >= 0);
            Linfo[j].u[k] = pid;
            Linfo[j].c0[k] = (uint8_t)((s * comb4[k][0]) % 3);
            Linfo[j].c1[k] = (uint8_t)((s * comb4[k][1]) % 3);
        }
    }

    // For each A_i (3-space):
    //   - dual_pts[i]: the 4 canonical PG(4,3) points x orthogonal to A_i
    //   - qcols[i]: the 2 non-pivot columns of A_i (basis of GF(3)^5 / A_i)
    //   - v_func[i][vi][p]: for vi in 0..8 (encoding (d0, d1) in GF(3)^2), dot(v_rep, dual_pts[i][p]) in {0,1,2}
    vector<array<int, 4>> dual_pts(N);
    vector<array<int, 2>> qcols(N);
    vector<array<array<uint8_t, 4>, 9>> v_func(N);

    for (int i = 0; i < N; ++i) {
        int cnt_d = 0;
        for (int pid = 0; pid < 121; ++pid) {
            const Vec5& x = all_pg43_points[pid];
            if (dot3(x, A_list[i][0]) == 0 && dot3(x, A_list[i][1]) == 0 && dot3(x, A_list[i][2]) == 0) {
                dual_pts[i][cnt_d++] = pid;
            }
        }
        assert(cnt_d == 4);

        bool is_piv[5] = {false};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 5; ++c)
                if (A_list[i][r][c]) { is_piv[c] = true; break; }
        int q = 0;
        for (int c = 0; c < 5; ++c) if (!is_piv[c]) qcols[i][q++] = c;
        assert(q == 2);

        for (int vi = 0; vi < 9; ++vi) {
            Vec5 v{};
            v[qcols[i][0]] = (uint8_t)(vi % 3);
            v[qcols[i][1]] = (uint8_t)(vi / 3);
            for (int p = 0; p < 4; ++p) {
                v_func[i][vi][p] = dot3(v, all_pg43_points[dual_pts[i][p]]);
            }
        }
    }

    // Precompute linear combination lookup for vi in 0..8:
    // lin_comb[c0][v1][c1][v2] = index in 0..8 of c0*v1 + c1*v2 in GF(3)^2
    uint8_t lin_comb[3][9][3][9];
    for (int c0 = 0; c0 < 3; ++c0)
        for (int v1 = 0; v1 < 9; ++v1)
            for (int c1 = 0; c1 < 3; ++c1)
                for (int v2 = 0; v2 < 9; ++v2) {
                    int a0 = (c0 * (v1 % 3) + c1 * (v2 % 3)) % 3;
                    int a1 = (c0 * (v1 / 3) + c1 * (v2 / 3)) % 3;
                    lin_comb[c0][v1][c1][v2] = (uint8_t)(a0 + 3 * a1);
                }

    // L1-resident count array: c_val[x][u][b] (121 * 121 * 3 = 43,923 bytes!)
    uint8_t c_val[121][121][3] = {};
    vector<int> perm(N);
    iota(perm.begin(), perm.end(), 0);
    mt19937 rng(20261235);
    shuffle(perm.begin(), perm.end(), rng);
    vector<int> v1_cur(N), v2_cur(N);
    for (int i = 0; i < N; ++i) {
        v1_cur[i] = rng() % 9;
        v2_cur[i] = rng() % 9;
    }

    long long energy = 0;
    auto toggle = [&](int i, int p_idx, int v1, int v2, int sign) {
        const auto& L = Linfo[p_idx];
        const auto& dp = dual_pts[i];
        for (int k = 0; k < 4; ++k) {
            int uk = L.u[k];
            int vi = lin_comb[L.c0[k]][v1][L.c1[k]][v2];
            const auto& vf = v_func[i][vi];
            for (int p = 0; p < 4; ++p) {
                uint8_t& cell = c_val[dp[p]][uk][vf[p]];
                if (sign == 1) energy += cell++;
                else energy -= --cell;
            }
        }
    };

    for (int i = 0; i < N; ++i) toggle(i, perm[i], v1_cur[i], v2_cur[i], +1);
    cout << "A_3(10,6;5) initial E = " << energy << endl;

    // Best (v1, v2) in 0..80 for placing node i onto line p_idx (16 * 9 + 81*4 ops -> ultra fast!)
    auto best_lift = [&](int i, int p_idx, int& out_v1, int& out_v2) -> int {
        const auto& L = Linfo[p_idx];
        const auto& dp = dual_pts[i];
        int cost_k[4][9];
        for (int k = 0; k < 4; ++k) {
            int uk = L.u[k];
            for (int vi = 0; vi < 9; ++vi) {
                const auto& vf = v_func[i][vi];
                cost_k[k][vi] = c_val[dp[0]][uk][vf[0]] + c_val[dp[1]][uk][vf[1]]
                              + c_val[dp[2]][uk][vf[2]] + c_val[dp[3]][uk][vf[3]];
            }
        }
        int best_c = 1e9;
        int bv1 = 0, bv2 = 0;
        const uint8_t c00 = L.c0[0], c10 = L.c1[0];
        const uint8_t c01 = L.c0[1], c11 = L.c1[1];
        const uint8_t c02 = L.c0[2], c12 = L.c1[2];
        const uint8_t c03 = L.c0[3], c13 = L.c1[3];
        for (int v1 = 0; v1 < 9; ++v1) {
            for (int v2 = 0; v2 < 9; ++v2) {
                int tot = cost_k[0][lin_comb[c00][v1][c10][v2]]
                        + cost_k[1][lin_comb[c01][v1][c11][v2]]
                        + cost_k[2][lin_comb[c02][v1][c12][v2]]
                        + cost_k[3][lin_comb[c03][v1][c13][v2]];
                if (tot < best_c) {
                    best_c = tot;
                    bv1 = v1;
                    bv2 = v2;
                    if (best_c == 0) { out_v1 = bv1; out_v2 = bv2; return 0; }
                }
            }
        }
        out_v1 = bv1;
        out_v2 = bv2;
        return best_c;
    };

    // Simulated Annealing with two moves:
    //   1) Re-optimize lift (v1, v2) of a single conflicting node i
    //   2) Swap perm[i] <-> perm[j] between two nodes i, j and jointly optimize their lifts!
    double T = 1.4;
    const long long max_steps = 45000000;
    long long best_E = energy;
    uniform_real_distribution<double> u01(0.0, 1.0);

    for (long long step = 0; step < max_steps && energy > 0; ++step) {
        if ((step & 65535) == 0) {
            double frac = (double)step / (double)max_steps;
            T = max(0.04, 1.4 * pow(0.04 / 1.4, frac));
        }
        int i = rng() % N;
        int pi = perm[i], ov1i = v1_cur[i], ov2i = v2_cur[i];
        long long E0 = energy;
        toggle(i, pi, ov1i, ov2i, -1);
        int ci = (int)(E0 - energy);
        if (ci == 0 && (rng() & 3)) {
            toggle(i, pi, ov1i, ov2i, +1);
            continue;
        }
        int j = rng() % (N - 1);
        if (j >= i) ++j;
        int pj = perm[j], ov1j = v1_cur[j], ov2j = v2_cur[j];
        toggle(j, pj, ov1j, ov2j, -1);
        int old_pair_cost = (int)(E0 - energy);

        // Try swapping lines: i gets pj, j gets pi
        int nv1i, nv2i, nv1j, nv2j;
        int new_ci = best_lift(i, pj, nv1i, nv2i);
        toggle(i, pj, nv1i, nv2i, +1);
        int new_cj = best_lift(j, pi, nv1j, nv2j);
        int new_pair_cost = new_ci + new_cj;

        int delta = new_pair_cost - old_pair_cost;
        bool accept = (delta <= 0) || (delta <= 3 && u01(rng) < exp(-(double)delta / T));
        if (accept) {
            perm[i] = pj; v1_cur[i] = nv1i; v2_cur[i] = nv2i;
            perm[j] = pi; v1_cur[j] = nv1j; v2_cur[j] = nv2j;
            toggle(j, pi, nv1j, nv2j, +1);
            if (energy < best_E) {
                best_E = energy;
                if (best_E <= 30 || best_E % 100 == 0) {
                    cout << "  step " << step << " (T=" << T << "): best_E = " << best_E << endl;
                }
            }
        } else {
            toggle(i, pj, nv1i, nv2i, -1);
            toggle(i, pi, ov1i, ov2i, +1);
            toggle(j, pj, ov1j, ov2j, +1);
        }
    }

    cout << "A_3(10,6;5) finished with E = " << energy << " in "
         << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s" << endl;

    if (energy != 0) {
        cerr << "Did not reach E=0 (best_E=" << best_E << ")" << endl;
        return 1;
    }

    // Build ternary 5x5 Gabidulin MRD basis (dim = 15 over GF(3), min rank 3)
    vector<array<Vec5, 5>> mrd_basis;
    for (int t = 0; t < 3; ++t) {
        array<Vec5, 5> zpow{};
        for (int r = 0; r < 5; ++r) {
            Vec5 z{};
            z[r] = 1;
            for (int s = 0; s < t; ++s) z = gf243_frob(z);
            zpow[r] = z;
        }
        for (int b = 0; b < 5; ++b) {
            Vec5 c{};
            c[b] = 1;
            array<Vec5, 5> mat{};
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
        array<array<uint8_t, 10>, 5> W{};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 5; ++c) W[r][5 + c] = A_list[i][r][c];
        int pi = perm[i];
        for (int c = 0; c < 5; ++c) {
            W[3][c] = P_list[pi][0][c];
            W[4][c] = P_list[pi][1][c];
        }
        W[3][5 + qcols[i][0]] = (uint8_t)(v1_cur[i] % 3);
        W[3][5 + qcols[i][1]] = (uint8_t)(v1_cur[i] / 3);
        W[4][5 + qcols[i][0]] = (uint8_t)(v2_cur[i] % 3);
        W[4][5 + qcols[i][1]] = (uint8_t)(v2_cur[i] / 3);
        for (int r = 0; r < 5; ++r) {
            if (r) fout << " ";
            for (int c = 0; c < 10; ++c) fout << (int)W[r][c];
        }
        fout << "\n";
    }
    cout << "SUCCESS! Wrote results/witness_a3_10_6_5_14350117_lmrd.txt!" << endl;
    return 0;
}
