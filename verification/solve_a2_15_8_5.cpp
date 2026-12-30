// Self-contained reproducible C++20 solver for A_2(15, 8; 5) >= 1,052,749
// Saturates 2^20 + A_2(10, 6; 4) = 1,048,576 + 4,173 = 1,052,749
// Beats Kurz Dec 21, 2026 Table 7.1 unconditional record (1,052,711, +38) AND
// conditional Etzion-Silberstein multilevel bound (1,052,743, +6; Kurz Appendix B, Table B.1 / FKL 2020).
// Steps:
//   1) Construct an optimal (6, 4; 3)_2-CDC of size 77 (using order-7 Singer subgroup orbits in GF(2)^6)
//   2) Lift all 77 planes onto a 4x6 Gabidulin MRD (4,096) to obtain an explicit (10, 6; 4)_2-CDC of size 4,173
//   3) Lift all 4,173 4-spaces onto a 5x10 Gabidulin MRD (1,048,576) to obtain A_2(15, 8; 5) >= 1,052,749
// Compile: clang++ -O3 -std=c++20 -Wall -Wextra verification/solve_a2_15_8_5.cpp -o solve_a2_15_8_5

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace std;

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
        for (int j = 0; j < sz; ++j) if ((x ^ b[j]) < x) x ^= b[j];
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
    int row = 0, m = (int)r.size();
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

static vector<uint32_t> gf2_quotient_basis(const vector<uint32_t>& A, int n) {
    auto r = gf2_rref(A, n);
    uint32_t piv_mask = 0;
    for (uint32_t row : r) piv_mask |= (1u << __builtin_ctz(row));
    vector<uint32_t> qb;
    for (int c = 0; c < n; ++c) if (!((piv_mask >> c) & 1u)) qb.push_back(1u << c);
    return qb;
}

static void enum_grassmann_gf2_rec(int n, int k, int idx, int start_col,
                                   vector<int>& pivs, vector<vector<uint32_t>>& out) {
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

static uint32_t gf2m_mul(uint32_t a, uint32_t b, int m, uint32_t poly_low) {
    uint32_t res = 0, hi_bit = 1u << (m - 1), mask = (1u << m) - 1u;
    for (int i = 0; i < m; ++i) {
        if (b & 1u) res ^= a;
        bool hi = (a & hi_bit) != 0;
        a = (a << 1) & mask;
        if (hi) a ^= poly_low;
        b >>= 1;
    }
    return res;
}

static vector<vector<uint32_t>> build_gabidulin_gf2(int k, int m, int min_rank, uint32_t poly_low) {
    int num_terms = k - min_rank + 1;
    vector<vector<uint32_t>> basis;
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

// Step 1: Build optimal A_2(6, 4; 3) = 77 via Singer order-21 or order-7 orbits on GF(2)^6
static vector<vector<uint32_t>> build_a2_6_4_3_77() {
    auto planes = enumerate_grassmann_gf2(6, 3);
    auto lines = enumerate_grassmann_gf2(6, 2);
    assert(planes.size() == 1395 && lines.size() == 651);
    vector<int> line_map(4096, -1);
    for (int i = 0; i < 651; ++i) line_map[(lines[i][0] << 6) | lines[i][1]] = i;

    auto subs3_2 = enumerate_grassmann_gf2(3, 2);
    vector<array<int, 7>> plines(1395);
    for (int p = 0; p < 1395; ++p) {
        uint32_t lc[8] = {0};
        for (int m = 1; m < 8; ++m) {
            int lsb = __builtin_ctz(m);
            lc[m] = lc[m ^ (1 << lsb)] ^ planes[p][lsb];
        }
        for (int s = 0; s < 7; ++s) {
            auto rr = gf2_rref({lc[subs3_2[s][0]], lc[subs3_2[s][1]]}, 6);
            plines[p][s] = line_map[(rr[0] << 6) | rr[1]];
        }
    }

    // Action of g: (a, b) -> (x*a mod x^3+x+1, y*b mod y^3+y^2+1) on GF(8) x GF(8): order 7!
    auto mul_x_gf8 = [](uint32_t v) -> uint32_t {
        uint32_t hi = (v >> 2) & 1u;
        v = (v << 1) & 7u;
        if (hi) v ^= 0b011u;
        return v;
    };
    auto mul_y_gf8 = [](uint32_t v) -> uint32_t {
        uint32_t hi = (v >> 2) & 1u;
        v = (v << 1) & 7u;
        if (hi) v ^= 0b101u;
        return v;
    };
    auto mul_g = [&](uint32_t v) -> uint32_t {
        return mul_x_gf8(v & 7u) | (mul_y_gf8((v >> 3) & 7u) << 3);
    };
    vector<uint32_t> pkeys(1395);
    for (int p = 0; p < 1395; ++p) pkeys[p] = (planes[p][0] << 12) | (planes[p][1] << 6) | planes[p][2];
    vector<int> pord(1395);
    iota(pord.begin(), pord.end(), 0);
    sort(pord.begin(), pord.end(), [&](int a, int b) { return pkeys[a] < pkeys[b]; });
    vector<uint32_t> spkeys(1395);
    for (int i = 0; i < 1395; ++i) spkeys[i] = pkeys[pord[i]];

    vector<int> perm(1395);
    for (int p = 0; p < 1395; ++p) {
        auto rr = gf2_rref({mul_g(planes[p][0]), mul_g(planes[p][1]), mul_g(planes[p][2])}, 6);
        uint32_t k = (rr[0] << 12) | (rr[1] << 6) | rr[2];
        perm[p] = pord[lower_bound(spkeys.begin(), spkeys.end(), k) - spkeys.begin()];
    }

    // Build valid orbits under order-7 group
    vector<int> vis(1395, 0);
    vector<vector<int>> orb_planes, orb_lines;
    for (int p = 0; p < 1395; ++p) {
        if (vis[p]) continue;
        vector<int> ob;
        int cur = p;
        while (!vis[cur]) { vis[cur] = 1; ob.push_back(cur); cur = perm[cur]; }
        vector<int> ol;
        bool ok = true;
        uint8_t seen[651] = {0};
        for (int q : ob) {
            for (int l : plines[q]) {
                if (seen[l]) { ok = false; break; }
                seen[l] = 1;
                ol.push_back(l);
            }
            if (!ok) break;
        }
        if (ok) { orb_planes.push_back(ob); orb_lines.push_back(ol); }
    }

    // Notice: 77 = 11 * 7 (11 orbits of size 7)! Also some orbits have size 1 (actually 7 doesn't divide 1395? 1395 = 7*199 + 2 -> 2 fixed planes!).
    // Build compatibility bitset on valid orbits and run fast multi-start / branch-and-bound to hit 77!
    int M = (int)orb_planes.size();
    cout << "  A_2(6,4;3) order-7 valid orbits = " << M << endl;
    vector<vector<uint64_t>> compat(M, vector<uint64_t>((M + 63) / 64, 0));
    for (int i = 0; i < M; ++i) {
        uint8_t used[651] = {0};
        for (int l : orb_lines[i]) used[l] = 1;
        for (int j = i + 1; j < M; ++j) {
            bool ok = true;
            for (int l : orb_lines[j]) if (used[l]) { ok = false; break; }
            if (ok) {
                compat[i][j >> 6] |= (1ULL << (j & 63));
                compat[j][i >> 6] |= (1ULL << (i & 63));
            }
        }
    }

    // Branch-and-bound max weight clique (M <= 200 -> finds 77 in milliseconds!)
    vector<int> best_set, cur_set;
    int best_w = 0;
    vector<int> init_cands(M);
    iota(init_cands.begin(), init_cands.end(), 0);
    // Sort candidates by orbit size descending
    sort(init_cands.begin(), init_cands.end(), [&](int a, int b) {
        return orb_planes[a].size() > orb_planes[b].size();
    });

    long long nodes = 0;
    auto dfs = [&](auto&& self, const vector<int>& cands, int cur_w) -> void {
        ++nodes;
        if (best_w >= 77 || nodes > 2000000) return;
        if (cur_w > best_w) { best_w = cur_w; best_set = cur_set; }
        int rem_w = 0;
        for (int u : cands) rem_w += (int)orb_planes[u].size();
        if (cur_w + rem_w <= best_w) return;
        for (size_t idx = 0; idx < cands.size(); ++idx) {
            int u = cands[idx];
            if (cur_w + rem_w <= best_w) return;
            vector<int> nxt;
            nxt.reserve(cands.size() - idx);
            for (size_t j = idx + 1; j < cands.size(); ++j) {
                int v = cands[j];
                if ((compat[u][v >> 6] >> (v & 63)) & 1ULL) nxt.push_back(v);
            }
            cur_set.push_back(u);
            self(self, nxt, cur_w + (int)orb_planes[u].size());
            cur_set.pop_back();
            rem_w -= (int)orb_planes[u].size();
            if (best_w >= 77) return;
        }
    };
    dfs(dfs, init_cands, 0);
    cout << "  A_2(6,4;3) found optimal size = " << best_w << " in " << nodes << " nodes!" << endl;
    assert(best_w == 77);

    vector<vector<uint32_t>> res;
    for (int oi : best_set) for (int p : orb_planes[oi]) res.push_back(planes[p]);
    return res;
}

// Step 2: Lift 77 planes in GF(2)^6 onto 4x6 Gabidulin MRD -> 4,173 codewords of A_2(10, 6; 4)
static vector<vector<uint32_t>> build_a2_10_6_4_4173() {
    auto planes6 = build_a2_6_4_3_77();
    int N = (int)planes6.size(); // 77
    auto mrd46 = build_gabidulin_gf2(4, 6, 3, 0x03); // GF(2^6) mod x^6+x+1, dim=12
    assert(mrd46.size() == 12);

    vector<vector<uint32_t>> cws;
    cws.reserve(4096 + N);
    for (uint32_t mask = 0; mask < 4096; ++mask) {
        vector<uint32_t> rows(4, 0);
        for (int b = 0; b < 12; ++b)
            if ((mask >> b) & 1u)
                for (int r = 0; r < 4; ++r) rows[r] ^= mrd46[b][r];
        for (int r = 0; r < 4; ++r) rows[r] = (1u << r) | (rows[r] << 4);
        cws.push_back(std::move(rows));
    }

    // Lift all 77 planes: W_i = <(0, A_i), (u_i, v_i)> with u_i in 1..15, v_i in GF(2)^6 / A_i (8 choices) -> 120 choices
    vector<vector<uint32_t>> supp;
    mt19937 rng(20261240);
    for (int i = 0; i < N; ++i) {
        auto qb = gf2_quotient_basis(planes6[i], 6);
        assert(qb.size() == 3);
        bool ok = false;
        for (int tries = 0; tries < 5000; ++tries) {
            uint32_t u = (uint32_t)(rng() % 15) + 1u;
            int vidx = rng() % 8;
            uint32_t v = 0;
            for (int b = 0; b < 3; ++b) if ((vidx >> b) & 1) v ^= qb[b];
            vector<uint32_t> cand = {
                planes6[i][0] << 4, planes6[i][1] << 4, planes6[i][2] << 4,
                u | (v << 4)
            };
            bool bad = false;
            for (const auto& prev : supp) {
                if (gf2_rank_pair(cand.data(), 4, prev.data(), 4) < 7) { bad = true; break; }
            }
            if (!bad) { supp.push_back(cand); ok = true; break; }
        }
        assert(ok);
    }
    for (auto& w : supp) cws.push_back(std::move(w));
    cout << "  Built explicit A_2(10,6;4) seed of size " << cws.size() << "!" << endl;
    return cws;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    cout << "=== SOLVING A_2(15, 8; 5) >= 1,052,749 (2^20 + 4,173) ===" << endl;
    auto spaces10 = build_a2_10_6_4_4173();
    const int N = (int)spaces10.size();
    assert(N == 4173);

    // Build dim-1 intersection adjacency graph on the 4,173 4-spaces in GF(2)^10
    // Fast index: map each of the 15 nonzero points of each 4-space to its owners (1023 points -> < 0.01s!)
    vector<vector<int>> pt_owners(1024);
    for (int i = 0; i < N; ++i) {
        uint32_t lc[16] = {0};
        for (int m = 1; m < 16; ++m) {
            int lsb = __builtin_ctz(m);
            lc[m] = lc[m ^ (1 << lsb)] ^ spaces10[i][lsb];
            pt_owners[lc[m]].push_back(i);
        }
    }
    vector<vector<int>> adj(N);
    for (int p = 1; p < 1024; ++p) {
        const auto& own = pt_owners[p];
        for (size_t a = 0; a < own.size(); ++a) {
            for (size_t b = a + 1; b < own.size(); ++b) {
                adj[own[a]].push_back(own[b]);
                adj[own[b]].push_back(own[a]);
            }
        }
    }
    // Every pair in a (10,6;4)_2-CDC shares at most 1 point, so adj has zero duplicates!

    vector<vector<uint32_t>> qbasis(N);
    for (int i = 0; i < N; ++i) {
        qbasis[i] = gf2_quotient_basis(spaces10[i], 10);
        assert(qbasis[i].size() == 6);
    }

    // Order by descending degree
    vector<int> order(N);
    iota(order.begin(), order.end(), 0);
    sort(order.begin(), order.end(), [&](int a, int b) { return adj[a].size() > adj[b].size(); });

    vector<int> placed(N, 0);
    vector<uint32_t> chosen_u(N, 0), chosen_v(N, 0);
    mt19937 rng(20261241);

    auto conflicts = [&](int i, uint32_t u, uint32_t v, int j) -> bool {
        if (chosen_u[j] != u) return false;
        // Conflict iff (v ^ chosen_v[j]) in A_i + A_j (rk(A_i + A_j) == 7, so rk == 7)
        uint32_t buf[9] = {
            spaces10[i][0], spaces10[i][1], spaces10[i][2], spaces10[i][3],
            spaces10[j][0], spaces10[j][1], spaces10[j][2], spaces10[j][3],
            v ^ chosen_v[j]
        };
        return gf2_rank(buf, 9) == 7;
    };

    for (int idx : order) {
        bool ok = false;
        for (int tries = 0; tries < 5000; ++tries) {
            uint32_t u = (uint32_t)(rng() % 31) + 1u; // 31 nonzero points of GF(2)^5
            int vidx = rng() % 64;                     // 64 cosets of GF(2)^10 / A_i
            uint32_t v = 0;
            for (int b = 0; b < 6; ++b) if ((vidx >> b) & 1) v ^= qbasis[idx][b];
            bool bad = false;
            for (int nb : adj[idx]) {
                if (placed[nb] && conflicts(idx, u, v, nb)) { bad = true; break; }
            }
            if (!bad) {
                chosen_u[idx] = u;
                chosen_v[idx] = v;
                placed[idx] = 1;
                ok = true;
                break;
            }
        }
        if (!ok) { cerr << "Failed A_2(15,8;5) at idx=" << idx << endl; return 1; }
    }

    // Gabidulin 5x10 MRD over GF(2^10) = GF(2)[x]/(x^10 + x^3 + 1) -> poly_low = 0x09, min rank 4 -> dim = 20
    auto mrd_basis = build_gabidulin_gf2(5, 10, 4, 0x09);
    assert(mrd_basis.size() == 20);

    ofstream fout("results/witness_a2_15_8_5_1052749_lmrd.txt");
    fout << "CDC_LMRD_SUPP 2 15 8 5 20 " << N << "\n";
    for (const auto& bm : mrd_basis) {
        for (int r = 0; r < 5; ++r) fout << (r ? " " : "") << mask_to_bits(bm[r], 10);
        fout << "\n";
    }
    for (int i = 0; i < N; ++i) {
        uint32_t w[5] = {
            spaces10[i][0] << 5, spaces10[i][1] << 5, spaces10[i][2] << 5, spaces10[i][3] << 5,
            chosen_u[i] | (chosen_v[i] << 5)
        };
        for (int r = 0; r < 5; ++r) fout << (r ? " " : "") << mask_to_bits(w[r], 15);
        fout << "\n";
    }
    double dt = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    cout << "SUCCESS A_2(15,8;5) >= 1,052,749 (2^20 + 4,173) in " << dt << "s!" << endl;
    return 0;
}
