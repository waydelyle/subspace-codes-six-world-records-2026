// Pure non-LMRD orbit + local-search probe for A_3(6, 4; 3) (Bayreuth record: 754, UB: 784)
// Tests Singer / cyclic / subgroup orbits on PG(5, 3) (33,880 planes, 11,011 lines).
// Compile: clang++ -O3 -std=c++20 -Wall -Wextra verification/probe_a3_6_4_3.cpp -o probe_a3_6_4_3

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

using namespace std;

using Vec6 = array<uint8_t, 6>;

static int enc6(const Vec6& v) {
    return v[0] + 3 * (v[1] + 3 * (v[2] + 3 * (v[3] + 3 * (v[4] + 3 * v[5]))));
}

// Companion matrix multiplication on GF(3^6) = GF(3)[x]/(x^6 + 2x^4 + x^2 + 2x + 2)
// Wait: check x^6 + x + 2 over GF(3) - find a primitive poly of degree 6 over GF(3) dynamically!
static Vec6 mul_x_mod(const Vec6& v, const array<uint8_t, 6>& poly_neg) {
    Vec6 r{};
    uint8_t top = v[5];
    for (int i = 5; i >= 1; --i) r[i] = v[i - 1];
    r[0] = 0;
    if (top) {
        for (int i = 0; i < 6; ++i) r[i] = (uint8_t)((r[i] + top * poly_neg[i]) % 3);
    }
    return r;
}

static array<uint8_t, 6> find_primitive_poly_gf3_6() {
    // Find poly x^6 = c0 + c1*x + ... + c5*x^5 whose companion matrix has order 728 = 3^6 - 1
    mt19937 rng(42);
    for (int c0 = 1; c0 <= 2; ++c0)
        for (int c1 = 0; c1 < 3; ++c1)
            for (int c2 = 0; c2 < 3; ++c2)
                for (int c3 = 0; c3 < 3; ++c3)
                    for (int c4 = 0; c4 < 3; ++c4)
                        for (int c5 = 0; c5 < 3; ++c5) {
                            array<uint8_t, 6> pn = {(uint8_t)c0, (uint8_t)c1, (uint8_t)c2, (uint8_t)c3, (uint8_t)c4, (uint8_t)c5};
                            Vec6 cur = {1, 0, 0, 0, 0, 0};
                            int ord = 0;
                            for (int s = 1; s <= 728; ++s) {
                                cur = mul_x_mod(cur, pn);
                                if (cur[0] == 1 && cur[1] == 0 && cur[2] == 0 && cur[3] == 0 && cur[4] == 0 && cur[5] == 0) {
                                    ord = s;
                                    break;
                                }
                            }
                            if (ord == 728) return pn;
                        }
    assert(false);
    return {};
}

static void rref_k_6(vector<Vec6>& m) {
    int r = 0, rows = (int)m.size();
    for (int c = 0; c < 6 && r < rows; ++c) {
        int piv = -1;
        for (int i = r; i < rows; ++i) if (m[i][c]) { piv = i; break; }
        if (piv == -1) continue;
        swap(m[r], m[piv]);
        if (m[r][c] == 2) for (int j = c; j < 6; ++j) if (m[r][j]) m[r][j] = 3 - m[r][j];
        for (int i = 0; i < rows; ++i) {
            if (i == r || !m[i][c]) continue;
            uint8_t f = m[i][c];
            for (int j = c; j < 6; ++j) {
                int x = (int)m[i][j] - (int)f * (int)m[r][j];
                m[i][j] = (uint8_t)((x % 3 + 3) % 3);
            }
        }
        ++r;
    }
    m.resize(r);
}

static uint64_t pack_rref(const vector<Vec6>& m) {
    uint64_t k = 0;
    for (const auto& v : m) k = k * 729ULL + (uint64_t)enc6(v);
    return k;
}

int main() {
    auto t0 = chrono::steady_clock::now();
    auto pn = find_primitive_poly_gf3_6();
    cout << "Found primitive GF(3^6) recurrence: x^6 = "
         << (int)pn[0] << " + " << (int)pn[1] << "x + " << (int)pn[2] << "x^2 + "
         << (int)pn[3] << "x^3 + " << (int)pn[4] << "x^4 + " << (int)pn[5] << "x^5" << endl;

    // Precompute action of Singer generator g (order 364 on projective points of PG(5,3))
    // Test subgroups of order d dividing 364: 364, 182, 91, 52, 28, 26, 14, 13
    Vec6 g_pow[365];
    Vec6 x = {1, 0, 0, 0, 0, 0};
    // Build multiplication table: action of g^step on every vector v in 0..728
    vector<int> step1(729);
    for (int code = 0; code < 729; ++code) {
        Vec6 v{}; int t = code;
        for (int i = 0; i < 6; ++i) { v[i] = t % 3; t /= 3; }
        step1[code] = enc6(mul_x_mod(v, pn));
    }
    (void)g_pow; (void)x;

    // Enumerate all 11,011 lines and 33,880 planes of GF(3)^6
    vector<uint64_t> all_lines;
    all_lines.reserve(11011);
    for (int c0 = 0; c0 < 6; ++c0)
        for (int c1 = c0 + 1; c1 < 6; ++c1) {
            vector<int> f0, f1;
            for (int c = c0 + 1; c < 6; ++c) if (c != c1) f0.push_back(c);
            for (int c = c1 + 1; c < 6; ++c) f1.push_back(c);
            int m0 = 1; for (size_t i = 0; i < f0.size(); ++i) m0 *= 3;
            int m1 = 1; for (size_t i = 0; i < f1.size(); ++i) m1 *= 3;
            for (int a = 0; a < m0; ++a) {
                Vec6 r0{}; r0[c0] = 1; int ta = a;
                for (int fc : f0) { r0[fc] = ta % 3; ta /= 3; }
                for (int b = 0; b < m1; ++b) {
                    Vec6 r1{}; r1[c1] = 1; int tb = b;
                    for (int fc : f1) { r1[fc] = tb % 3; tb /= 3; }
                    all_lines.push_back((uint64_t)enc6(r0) * 729ULL + (uint64_t)enc6(r1));
                }
            }
        }
    sort(all_lines.begin(), all_lines.end());
    assert(all_lines.size() == 11011);

    vector<array<Vec6, 3>> all_planes;
    vector<uint64_t> plane_keys;
    all_planes.reserve(33880);
    plane_keys.reserve(33880);
    for (int c0 = 0; c0 < 6; ++c0)
        for (int c1 = c0 + 1; c1 < 6; ++c1)
            for (int c2 = c1 + 1; c2 < 6; ++c2) {
                vector<int> f0, f1, f2;
                for (int c = c0 + 1; c < 6; ++c) if (c != c1 && c != c2) f0.push_back(c);
                for (int c = c1 + 1; c < 6; ++c) if (c != c2) f1.push_back(c);
                for (int c = c2 + 1; c < 6; ++c) f2.push_back(c);
                int m0 = 1, m1 = 1, m2 = 1;
                for (size_t i = 0; i < f0.size(); ++i) m0 *= 3;
                for (size_t i = 0; i < f1.size(); ++i) m1 *= 3;
                for (size_t i = 0; i < f2.size(); ++i) m2 *= 3;
                for (int a = 0; a < m0; ++a) {
                    Vec6 r0{}; r0[c0] = 1; int ta = a;
                    for (int fc : f0) { r0[fc] = ta % 3; ta /= 3; }
                    for (int b = 0; b < m1; ++b) {
                        Vec6 r1{}; r1[c1] = 1; int tb = b;
                        for (int fc : f1) { r1[fc] = tb % 3; tb /= 3; }
                        for (int d = 0; d < m2; ++d) {
                            Vec6 r2{}; r2[c2] = 1; int td = d;
                            for (int fc : f2) { r2[fc] = td % 3; td /= 3; }
                            all_planes.push_back({r0, r1, r2});
                            plane_keys.push_back(((uint64_t)enc6(r0) * 729ULL + (uint64_t)enc6(r1)) * 729ULL + (uint64_t)enc6(r2));
                        }
                    }
                }
            }
    assert(all_planes.size() == 33880);
    // Sort indices by plane_keys for binary search
    vector<int> pid_by_key(33880);
    iota(pid_by_key.begin(), pid_by_key.end(), 0);
    sort(pid_by_key.begin(), pid_by_key.end(), [&](int a, int b) { return plane_keys[a] < plane_keys[b]; });
    vector<uint64_t> sorted_pkeys(33880);
    for (int i = 0; i < 33880; ++i) sorted_pkeys[i] = plane_keys[pid_by_key[i]];

    auto find_plane = [&](const vector<Vec6>& rr) -> int {
        uint64_t k = pack_rref(rr);
        auto it = lower_bound(sorted_pkeys.begin(), sorted_pkeys.end(), k);
        return pid_by_key[it - sorted_pkeys.begin()];
    };

    // Precompute the 13 line indices in each plane (each 3-space in GF(3)^6 has [3 choose 2]_3 = 13 lines)
    // Enumerate 13 canonical 2-subspaces of GF(3)^3
    vector<array<array<uint8_t, 3>, 2>> subs3_2;
    for (int c0 = 0; c0 < 3; ++c0)
        for (int c1 = c0 + 1; c1 < 3; ++c1) {
            vector<int> f0, f1;
            for (int c = c0 + 1; c < 3; ++c) if (c != c1) f0.push_back(c);
            for (int c = c1 + 1; c < 3; ++c) f1.push_back(c);
            int m0 = 1, m1 = 1;
            for (size_t i = 0; i < f0.size(); ++i) m0 *= 3;
            for (size_t i = 0; i < f1.size(); ++i) m1 *= 3;
            for (int a = 0; a < m0; ++a) {
                array<uint8_t, 3> r0{}; r0[c0] = 1; int ta = a;
                for (int fc : f0) { r0[fc] = ta % 3; ta /= 3; }
                for (int b = 0; b < m1; ++b) {
                    array<uint8_t, 3> r1{}; r1[c1] = 1; int tb = b;
                    for (int fc : f1) { r1[fc] = tb % 3; tb /= 3; }
                    subs3_2.push_back({r0, r1});
                }
            }
        }
    assert(subs3_2.size() == 13);

    vector<array<uint16_t, 13>> plane_lines(33880);
    for (int p = 0; p < 33880; ++p) {
        for (int s = 0; s < 13; ++s) {
            vector<Vec6> rows(2);
            for (int rr = 0; rr < 2; ++rr) {
                rows[rr].fill(0);
                for (int k = 0; k < 3; ++k)
                    if (subs3_2[s][rr][k])
                        for (int c = 0; c < 6; ++c)
                            rows[rr][c] = (rows[rr][c] + subs3_2[s][rr][k] * all_planes[p][k][c]) % 3;
            }
            rref_k_6(rows);
            uint64_t lk = (uint64_t)enc6(rows[0]) * 729ULL + (uint64_t)enc6(rows[1]);
            auto it = lower_bound(all_lines.begin(), all_lines.end(), lk);
            plane_lines[p][s] = (uint16_t)(it - all_lines.begin());
        }
    }

    // Build Singer permutation on planes: perm_g[p]
    vector<int> perm_g(33880);
    for (int p = 0; p < 33880; ++p) {
        vector<Vec6> im(3);
        for (int k = 0; k < 3; ++k) im[k] = mul_x_mod(all_planes[p][k], pn);
        rref_k_6(im);
        perm_g[p] = find_plane(im);
    }

    // Test Singer subgroups of order ord in {26, 28, 52, 91, 182, 364}
    mt19937 rng(20261230);
    for (int ord : {364, 182, 91, 52, 28, 26}) {
        int exp_step = 364 / ord;
        vector<int> p_act(33880);
        for (int p = 0; p < 33880; ++p) {
            int cur = p;
            for (int s = 0; s < exp_step; ++s) cur = perm_g[cur];
            p_act[p] = cur;
        }
        // Decompose into valid (internally conflict-free) orbits
        vector<int> vis(33880, 0);
        vector<vector<int>> valid_orb_lines;
        vector<int> valid_orb_sz;
        vector<uint8_t> tmp_used(11011, 0);
        for (int p = 0; p < 33880; ++p) {
            if (vis[p]) continue;
            vector<int> orb;
            int cur = p;
            while (!vis[cur]) { vis[cur] = 1; orb.push_back(cur); cur = p_act[cur]; }
            bool ok = true;
            vector<int> olines;
            olines.reserve(orb.size() * 13);
            for (int q : orb) {
                for (int s = 0; s < 13; ++s) {
                    int l = plane_lines[q][s];
                    if (tmp_used[l]) { ok = false; break; }
                    tmp_used[l] = 1;
                    olines.push_back(l);
                }
                if (!ok) break;
            }
            for (int l : olines) tmp_used[l] = 0;
            if (ok) {
                valid_orb_lines.push_back(std::move(olines));
                valid_orb_sz.push_back((int)orb.size());
            }
        }
        int M = (int)valid_orb_sz.size();
        // Multi-start randomized greedy + 1-2 swap over valid orbits!
        int best_sz = 0;
        vector<int> l_owner(11011, -1);
        for (int trial = 0; trial < 200; ++trial) {
            fill(l_owner.begin(), l_owner.end(), -1);
            vector<int> ord_idx(M);
            iota(ord_idx.begin(), ord_idx.end(), 0);
            shuffle(ord_idx.begin(), ord_idx.end(), rng);
            int cur_sz = 0;
            for (int oi : ord_idx) {
                bool ok = true;
                for (int l : valid_orb_lines[oi]) if (l_owner[l] != -1) { ok = false; break; }
                if (ok) {
                    for (int l : valid_orb_lines[oi]) l_owner[l] = oi;
                    cur_sz += valid_orb_sz[oi];
                }
            }
            if (cur_sz > best_sz) best_sz = cur_sz;
        }
        cout << "  Singer subgroup order " << ord << ": valid_orbits=" << M
             << ", best_code_size=" << best_sz << " (record=754)" << endl;
    }

    cout << "Probe finished in " << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << "s" << endl;
    return 0;
}
