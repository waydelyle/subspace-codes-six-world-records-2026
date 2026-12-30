// Standalone, zero-shared-code independent verifier for constant-dimension subspace codes.
// Supports:
//   1) CDC_EXPLICIT q n d k count
//   2) CDC_LMRD_SUPP q n d k mrd_dim supp_count
// Usage:
//   verify_cdc <witness_file> [--expect-size <total_codewords>]
// Uses exact GF(q) (q in {2, 3}) Gaussian elimination from scratch.
// Performs 100% exhaustive verification of every codeword rank, uniqueness,
// pairwise subspace distance, strict EOF (no trailing data / understated count),
// and explicit parameter/storage bounds checks.

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

struct Mat {
    int rows = 0;
    int cols = 0;
    int q = 2;
    vector<uint8_t> a; // row-major, entries in {0, ..., q-1}
    uint8_t& at(int r, int c) { return a[r * cols + c]; }
    uint8_t at(int r, int c) const { return a[r * cols + c]; }
};

static inline uint8_t gf_mod(int x, int q) {
    int r = x % q;
    return static_cast<uint8_t>(r < 0 ? r + q : r);
}

static inline uint8_t gf_inv(uint8_t x, int q) {
    if (q == 2) return 1; // x == 1
    // q == 3: inv(1)=1, inv(2)=2
    return x;
}

// Compute exact RREF in-place and return rank.
static int rref_inplace(Mat& m) {
    int r = 0;
    const int q = m.q;
    for (int c = 0; c < m.cols && r < m.rows; ++c) {
        int piv = -1;
        for (int i = r; i < m.rows; ++i) {
            if (m.at(i, c) != 0) {
                piv = i;
                break;
            }
        }
        if (piv == -1) continue;
        if (piv != r) {
            for (int j = 0; j < m.cols; ++j) {
                swap(m.at(r, j), m.at(piv, j));
            }
        }
        uint8_t invp = gf_inv(m.at(r, c), q);
        if (invp != 1) {
            for (int j = c; j < m.cols; ++j) {
                m.at(r, j) = (m.at(r, j) * invp) % q;
            }
        }
        for (int i = 0; i < m.rows; ++i) {
            if (i == r) continue;
            uint8_t f = m.at(i, c);
            if (f == 0) continue;
            for (int j = c; j < m.cols; ++j) {
                int v = (int)m.at(i, j) - (int)f * (int)m.at(r, j);
                m.at(i, j) = gf_mod(v, q);
            }
        }
        ++r;
    }
    return r;
}

// Fast exact rank for GF(2) rows stored as uint32_t bitmasks (n <= 32).
static inline int rank_gf2_masks(const uint32_t* rows, int nrows) {
    uint32_t basis[32];
    int sz = 0;
    for (int i = 0; i < nrows; ++i) {
        uint32_t x = rows[i];
        for (int j = 0; j < sz; ++j) {
            uint32_t b = basis[j];
            if ((x ^ b) < x) x ^= b;
        }
        if (x) {
            basis[sz++] = x;
            for (int j = sz - 1; j > 0 && basis[j] > basis[j - 1]; --j) {
                swap(basis[j], basis[j - 1]);
            }
        }
    }
    return sz;
}

// Fast exact canonical RREF for GF(2) t-space (t <= 4, n <= 16) packed into uint64_t.
static inline uint64_t canonical_rref_gf2_packed(uint32_t* r, int t) {
    int row = 0;
    for (int col = 0; col < 16 && row < t; ++col) {
        int piv = -1;
        for (int i = row; i < t; ++i) {
            if ((r[i] >> col) & 1u) {
                piv = i;
                break;
            }
        }
        if (piv == -1) continue;
        swap(r[row], r[piv]);
        for (int i = 0; i < t; ++i) {
            if (i != row && ((r[i] >> col) & 1u)) {
                r[i] ^= r[row];
            }
        }
        ++row;
    }
    uint64_t key = 0;
    for (int i = 0; i < t; ++i) {
        key = (key << 16) | (uint64_t)(r[i] & 0xFFFFu);
    }
    return key;
}

// Exact rank of stacked matrix (A; B) over GF(q)
static int stacked_rank(const Mat& A, const Mat& B) {
    Mat C;
    C.rows = A.rows + B.rows;
    C.cols = A.cols;
    C.q = A.q;
    C.a.resize((size_t)C.rows * (size_t)C.cols);
    copy(A.a.begin(), A.a.end(), C.a.begin());
    copy(B.a.begin(), B.a.end(), C.a.begin() + A.a.size());
    return rref_inplace(C);
}

static bool parse_row_string(const string& s, int n, int q, uint8_t* dst) {
    if ((int)s.size() != n) return false;
    for (int j = 0; j < n; ++j) {
        char ch = s[j];
        if (ch < '0' || ch >= '0' + q) return false;
        dst[j] = (uint8_t)(ch - '0');
    }
    return true;
}

static string mat_key(const Mat& m) {
    string s;
    s.reserve(m.a.size());
    for (uint8_t v : m.a) s.push_back((char)('0' + v));
    return s;
}

// Exact Gaussian binomial coefficient [k choose t]_2
static size_t qbin2(int k, int t) {
    if (t < 0 || t > k) return 0;
    size_t num = 1, den = 1;
    for (int i = 0; i < t; ++i) {
        num *= ((1ULL << (k - i)) - 1ULL);
        den *= ((1ULL << (i + 1)) - 1ULL);
    }
    return num / den;
}

// Enumerate all t-subspaces of GF(2)^k (canonical RREF rows of length k, k <= 6, t in {2, 3})
static vector<vector<uint8_t>> generate_all_t_subspaces_gf2(int k, int t) {
    vector<vector<uint8_t>> res;
    if (k < t || k > 6 || (t != 2 && t != 3)) {
        cerr << "INTERNAL ERROR: unsupported generate_all_t_subspaces_gf2(k=" << k << ", t=" << t << ")" << endl;
        exit(2);
    }
    if (t == 2) {
        for (int c0 = 0; c0 < k; ++c0) {
            for (int c1 = c0 + 1; c1 < k; ++c1) {
                vector<int> free0, free1;
                for (int c = c0 + 1; c < k; ++c) if (c != c1) free0.push_back(c);
                for (int c = c1 + 1; c < k; ++c) free1.push_back(c);
                int m0 = 1 << free0.size();
                int m1 = 1 << free1.size();
                for (int i0 = 0; i0 < m0; ++i0) {
                    uint8_t r0 = (uint8_t)(1u << c0);
                    for (size_t j = 0; j < free0.size(); ++j) if ((i0 >> j) & 1) r0 |= (uint8_t)(1u << free0[j]);
                    for (int i1 = 0; i1 < m1; ++i1) {
                        uint8_t r1 = (uint8_t)(1u << c1);
                        for (size_t j = 0; j < free1.size(); ++j) if ((i1 >> j) & 1) r1 |= (uint8_t)(1u << free1[j]);
                        res.push_back({r0, r1});
                    }
                }
            }
        }
    } else if (t == 3) {
        for (int c0 = 0; c0 < k; ++c0) {
            for (int c1 = c0 + 1; c1 < k; ++c1) {
                for (int c2 = c1 + 1; c2 < k; ++c2) {
                    vector<int> free0, free1, free2;
                    for (int c = c0 + 1; c < k; ++c) if (c != c1 && c != c2) free0.push_back(c);
                    for (int c = c1 + 1; c < k; ++c) if (c != c2) free1.push_back(c);
                    for (int c = c2 + 1; c < k; ++c) free2.push_back(c);
                    int m0 = 1 << free0.size();
                    int m1 = 1 << free1.size();
                    int m2 = 1 << free2.size();
                    for (int i0 = 0; i0 < m0; ++i0) {
                        uint8_t r0 = (uint8_t)(1u << c0);
                        for (size_t j = 0; j < free0.size(); ++j) if ((i0 >> j) & 1) r0 |= (uint8_t)(1u << free0[j]);
                        for (int i1 = 0; i1 < m1; ++i1) {
                            uint8_t r1 = (uint8_t)(1u << c1);
                            for (size_t j = 0; j < free1.size(); ++j) if ((i1 >> j) & 1) r1 |= (uint8_t)(1u << free1[j]);
                            for (int i2 = 0; i2 < m2; ++i2) {
                                uint8_t r2 = (uint8_t)(1u << c2);
                                for (size_t j = 0; j < free2.size(); ++j) if ((i2 >> j) & 1) r2 |= (uint8_t)(1u << free2[j]);
                                res.push_back({r0, r1, r2});
                            }
                        }
                    }
                }
            }
        }
    }
    if (res.size() != qbin2(k, t)) {
        cerr << "INTERNAL ERROR: generated " << res.size() << " subspaces != qbin2(" << k << "," << t << ")=" << qbin2(k, t) << endl;
        exit(2);
    }
    return res;
}

static bool verify_codeword_set(const vector<Mat>& codes, int q, int n, int d, int k, const string& label) {
    const size_t N = codes.size();
    const int min_stacked_rank = k + d / 2;
    const int t = k - d / 2 + 1;

    cout << "[" << label << "] Checking exact rank = " << k << " and uniqueness for " << N << " codewords..." << endl;
    vector<Mat> rrefs(N);
    vector<string> keys(N);
    for (size_t i = 0; i < N; ++i) {
        rrefs[i] = codes[i];
        int rk = rref_inplace(rrefs[i]);
        if (rk != k) {
            cerr << "FAIL [" << label << "]: codeword " << i << " has rank " << rk << " != " << k << endl;
            return false;
        }
        keys[i] = mat_key(rrefs[i]);
    }
    vector<string> sorted_keys = keys;
    sort(sorted_keys.begin(), sorted_keys.end());
    for (size_t i = 1; i < N; ++i) {
        if (sorted_keys[i] == sorted_keys[i - 1]) {
            cerr << "FAIL [" << label << "]: duplicate codeword detected!" << endl;
            return false;
        }
    }
    cout << "[" << label << "] All " << N << " codewords have exact rank " << k << " and are pairwise distinct." << endl;

    if (N <= 10000) {
        cout << "[" << label << "] Running EXHAUSTIVE all-pairs rank check over "
             << (uint64_t)N * (N - 1) / 2 << " pairs..." << endl;
        int nthreads = max(1u, thread::hardware_concurrency());
        atomic<bool> failed{false};
        atomic<size_t> fail_i{0}, fail_j{0};
        atomic<int> fail_rk{0};

        const bool use_gf2_masks = (q == 2 && n <= 32 && 2 * k <= 32);
        vector<vector<uint32_t>> masks;
        if (use_gf2_masks) {
            masks.resize(N, vector<uint32_t>(k, 0));
            for (size_t i = 0; i < N; ++i) {
                for (int r = 0; r < k; ++r) {
                    uint32_t m = 0;
                    for (int c = 0; c < n; ++c) {
                        if (rrefs[i].at(r, c)) m |= (1u << c);
                    }
                    masks[i][r] = m;
                }
            }
        }

        atomic<size_t> next_i{0};
        auto worker = [&]() {
            uint32_t buf[32];
            while (!failed.load(memory_order_relaxed)) {
                size_t i = next_i.fetch_add(1, memory_order_relaxed);
                if (i >= N) break;
                for (size_t j = i + 1; j < N; ++j) {
                    int rk = 0;
                    if (use_gf2_masks) {
                        for (int r = 0; r < k; ++r) buf[r] = masks[i][r];
                        for (int r = 0; r < k; ++r) buf[k + r] = masks[j][r];
                        rk = rank_gf2_masks(buf, 2 * k);
                    } else {
                        rk = stacked_rank(rrefs[i], rrefs[j]);
                    }
                    if (rk < min_stacked_rank) {
                        if (!failed.exchange(true)) {
                            fail_i.store(i);
                            fail_j.store(j);
                            fail_rk.store(rk);
                        }
                        return;
                    }
                }
            }
        };
        vector<thread> threads;
        for (int t_id = 0; t_id < nthreads; ++t_id) threads.emplace_back(worker);
        for (auto& th : threads) th.join();

        if (failed.load()) {
            int rk = fail_rk.load();
            int dist = 2 * rk - 2 * k;
            cerr << "FAIL [" << label << "]: pair (" << fail_i.load() << ", " << fail_j.load()
                 << ") has stacked rank " << rk << " (subspace distance " << dist << " < " << d << ")!" << endl;
            return false;
        }
        cout << "[" << label << "] PASS: all " << (uint64_t)N * (N - 1) / 2
             << " pairs have exact subspace distance >= " << d << "." << endl;
        return true;
    }

    // Large N with q == 2, n <= 16, k <= 6, t in {2, 3}: exhaustive t-subspace packing uniqueness check
    if (q == 2 && n <= 16 && k <= 6 && (t == 2 || t == 3)) {
        auto t_subs = generate_all_t_subspaces_gf2(k, t);
        const size_t per_cw = t_subs.size();
        if (per_cw > 0 && N > numeric_limits<size_t>::max() / per_cw) {
            cerr << "Error: t-subspace count overflow." << endl;
            return false;
        }
        const size_t total_t = N * per_cw;
        cout << "[" << label << "] Running EXHAUSTIVE " << t << "-subspace packing check ("
             << N << " x " << per_cw << " = " << total_t << " canonical " << t << "-spaces)..." << endl;

        vector<vector<uint32_t>> masks(N, vector<uint32_t>(k, 0));
        for (size_t i = 0; i < N; ++i) {
            for (int r = 0; r < k; ++r) {
                uint32_t m = 0;
                for (int c = 0; c < n; ++c) if (rrefs[i].at(r, c)) m |= (1u << c);
                masks[i][r] = m;
            }
        }

        vector<uint64_t> all_keys(total_t);
        int nthreads = max(1u, thread::hardware_concurrency());
        auto worker = [&](int tid) {
            size_t start = (N * tid) / nthreads;
            size_t end = (N * (tid + 1)) / nthreads;
            uint32_t comb[4];
            for (size_t i = start; i < end; ++i) {
                const auto& mr = masks[i];
                size_t base = i * per_cw;
                for (size_t s = 0; s < per_cw; ++s) {
                    const auto& sub = t_subs[s];
                    for (int rr = 0; rr < t; ++rr) {
                        uint8_t coef = sub[rr];
                        uint32_t v = 0;
                        for (int b = 0; b < k; ++b) if ((coef >> b) & 1u) v ^= mr[b];
                        comb[rr] = v;
                    }
                    all_keys[base + s] = canonical_rref_gf2_packed(comb, t);
                }
            }
        };
        vector<thread> threads;
        for (int tid = 0; tid < nthreads; ++tid) threads.emplace_back(worker, tid);
        for (auto& th : threads) th.join();

        sort(all_keys.begin(), all_keys.end());
        for (size_t i = 1; i < total_t; ++i) {
            if (all_keys[i] == all_keys[i - 1]) {
                cerr << "FAIL [" << label << "]: duplicate " << t << "-subspace found (pairwise distance < " << d << ")!" << endl;
                return false;
            }
        }
        cout << "[" << label << "] PASS: all " << total_t << " canonical " << t
             << "-subspaces are 100% distinct (exact min distance >= " << d << ")." << endl;
        return true;
    }

    cerr << "Unsupported large-N verification configuration (q=" << q << ", n=" << n << ", k=" << k << ", t=" << t << ")." << endl;
    return false;
}

// Exhaustive MRD rank check for GF(2) linear matrix code: basis of D matrices of size k x m
static bool verify_mrd_gf2(const vector<Mat>& basis, int k, int m, int min_rank) {
    const int D = (int)basis.size();
    if (D <= 0 || D > 62 || k <= 0 || k > 16 || m <= 0 || m > 32) {
        cerr << "Error [LMRD]: unsupported GF(2) dimensions (D=" << D << ", k=" << k << ", m=" << m << ")." << endl;
        return false;
    }
    const uint64_t total = 1ULL << D;
    cout << "[LMRD] Exhaustively verifying GF(2) rank >= " << min_rank
         << " for all " << (total - 1) << " nonzero matrices in " << D << "-dim linear MRD code ("
         << k << "x" << m << ")..." << endl;

    vector<vector<uint32_t>> bmask(D, vector<uint32_t>(k, 0));
    for (int i = 0; i < D; ++i) {
        for (int r = 0; r < k; ++r) {
            uint32_t row = 0;
            for (int c = 0; c < m; ++c) if (basis[i].at(r, c)) row |= (1u << c);
            bmask[i][r] = row;
        }
    }

    int nthreads = max(1u, thread::hardware_concurrency());
    int split_bits = 0;
    while ((1 << split_bits) < nthreads && split_bits < D - 1) ++split_bits;
    int chunks = 1 << split_bits;
    int low_bits = D - split_bits;
    uint64_t chunk_sz = 1ULL << low_bits;

    atomic<bool> failed{false};
    atomic<uint64_t> fail_idx{0};
    atomic<int> fail_rk{0};
    atomic<int> next_chunk{0};

    auto worker = [&]() {
        uint32_t cur[16];
        while (!failed.load(memory_order_relaxed)) {
            int ch = next_chunk.fetch_add(1, memory_order_relaxed);
            if (ch >= chunks) break;
            for (int r = 0; r < k; ++r) cur[r] = 0;
            for (int b = 0; b < split_bits; ++b) {
                if ((ch >> b) & 1) {
                    int idx = low_bits + b;
                    for (int r = 0; r < k; ++r) cur[r] ^= bmask[idx][r];
                }
            }
            uint64_t prev_gray = 0;
            for (uint64_t step = 0; step < chunk_sz; ++step) {
                uint64_t gray = step ^ (step >> 1);
                if (step > 0) {
                    uint64_t diff = gray ^ prev_gray;
                    int bit = __builtin_ctzll(diff);
                    for (int r = 0; r < k; ++r) cur[r] ^= bmask[bit][r];
                }
                prev_gray = gray;
                if (ch == 0 && gray == 0) continue; // skip zero matrix
                int rk = rank_gf2_masks(cur, k);
                if (rk < min_rank) {
                    if (!failed.exchange(true)) {
                        fail_idx.store(((uint64_t)ch << low_bits) | gray);
                        fail_rk.store(rk);
                    }
                    return;
                }
            }
        }
    };

    vector<thread> threads;
    for (int t = 0; t < nthreads; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();

    if (failed.load()) {
        cerr << "FAIL [LMRD]: nonzero combination " << fail_idx.load()
             << " has GF(2) rank " << fail_rk.load() << " < " << min_rank << "!" << endl;
        return false;
    }
    cout << "[LMRD] PASS: all " << (total - 1) << " nonzero GF(2) matrices have exact rank >= " << min_rank << "." << endl;
    return true;
}

// Fast exact GF(3) rank for k x m matrix (k <= 8, m <= 8)
static inline int rank_gf3_small(const uint8_t* src, int k, int m) {
    uint8_t a[64];
    for (int i = 0; i < k * m; ++i) a[i] = src[i];
    int r = 0;
    for (int c = 0; c < m && r < k; ++c) {
        int piv = -1;
        for (int i = r; i < k; ++i) {
            if (a[i * m + c] != 0) { piv = i; break; }
        }
        if (piv == -1) continue;
        if (piv != r) {
            for (int j = c; j < m; ++j) swap(a[r * m + j], a[piv * m + j]);
        }
        uint8_t pv = a[r * m + c];
        if (pv == 2) {
            for (int j = c; j < m; ++j) {
                uint8_t v = a[r * m + j];
                a[r * m + j] = (v == 0) ? 0 : (3 - v);
            }
        }
        for (int i = r + 1; i < k; ++i) {
            uint8_t f = a[i * m + c];
            if (f == 0) continue;
            if (f == 1) {
                for (int j = c + 1; j < m; ++j) {
                    int v = (int)a[i * m + j] - (int)a[r * m + j];
                    a[i * m + j] = (uint8_t)(v < 0 ? v + 3 : v);
                }
            } else {
                for (int j = c + 1; j < m; ++j) {
                    int v = (int)a[i * m + j] + (int)a[r * m + j];
                    a[i * m + j] = (uint8_t)(v >= 3 ? v - 3 : v);
                }
            }
        }
        ++r;
    }
    return r;
}

// Exhaustive MRD rank check for GF(3) linear matrix code
static bool verify_mrd_gf3(const vector<Mat>& basis, int k, int m, int min_rank) {
    const int D = (int)basis.size();
    if (D <= 0 || D > 32 || k <= 0 || k > 8 || m <= 0 || m > 8) {
        cerr << "Error [LMRD]: unsupported GF(3) dimensions (D=" << D << ", k=" << k << ", m=" << m << ")." << endl;
        return false;
    }
    uint64_t total = 1;
    for (int i = 0; i < D; ++i) {
        if (total > numeric_limits<uint64_t>::max() / 3ULL) {
            cerr << "Error [LMRD]: GF(3) code size overflow." << endl;
            return false;
        }
        total *= 3ULL;
    }
    cout << "[LMRD] Exhaustively verifying GF(3) rank >= " << min_rank
         << " for all " << (total - 1) << " nonzero matrices in " << D << "-dim linear MRD code ("
         << k << "x" << m << ")..." << endl;

    const int sz = k * m;
    int split_trits = min(D - 1, 4);
    uint64_t chunks = 1;
    for (int i = 0; i < split_trits; ++i) chunks *= 3ULL;
    int low_trits = D - split_trits;
    uint64_t chunk_sz = 1;
    for (int i = 0; i < low_trits; ++i) chunk_sz *= 3ULL;

    int nthreads = max(1u, thread::hardware_concurrency());
    atomic<bool> failed{false};
    atomic<uint64_t> fail_idx{0};
    atomic<int> fail_rk{0};
    atomic<uint64_t> next_chunk{0};

    auto worker = [&]() {
        uint8_t cur[64];
        uint8_t digits[32];
        while (!failed.load(memory_order_relaxed)) {
            uint64_t ch = next_chunk.fetch_add(1, memory_order_relaxed);
            if (ch >= chunks) break;
            for (int p = 0; p < sz; ++p) cur[p] = 0;
            uint64_t tmp = ch;
            for (int b = 0; b < split_trits; ++b) {
                uint8_t d = (uint8_t)(tmp % 3);
                tmp /= 3;
                if (d != 0) {
                    const auto& B = basis[low_trits + b].a;
                    for (int p = 0; p < sz; ++p) cur[p] = (cur[p] + d * B[p]) % 3;
                }
            }
            for (int b = 0; b < low_trits; ++b) digits[b] = 0;
            for (uint64_t step = 0; step < chunk_sz; ++step) {
                if (!(ch == 0 && step == 0)) {
                    int rk = rank_gf3_small(cur, k, m);
                    if (rk < min_rank) {
                        if (!failed.exchange(true)) {
                            fail_idx.store(ch * chunk_sz + step);
                            fail_rk.store(rk);
                        }
                        return;
                    }
                }
                for (int b = 0; b < low_trits; ++b) {
                    digits[b]++;
                    const auto& B = basis[b].a;
                    for (int p = 0; p < sz; ++p) {
                        uint8_t v = cur[p] + B[p];
                        cur[p] = (v >= 3) ? (v - 3) : v;
                    }
                    if (digits[b] < 3) break;
                    digits[b] = 0;
                }
            }
        }
    };

    vector<thread> threads;
    for (int t = 0; t < nthreads; ++t) threads.emplace_back(worker);
    for (auto& th : threads) th.join();

    if (failed.load()) {
        cerr << "FAIL [LMRD]: nonzero combination " << fail_idx.load()
             << " has GF(3) rank " << fail_rk.load() << " < " << min_rank << "!" << endl;
        return false;
    }
    cout << "[LMRD] PASS: all " << (total - 1) << " nonzero GF(3) matrices have exact rank >= " << min_rank << "." << endl;
    return true;
}

static bool require_clean_eof(ifstream& fin, const string& context) {
    string extra;
    if (fin >> extra) {
        cerr << "FAIL [FORMAT]: unexpected trailing token '" << extra
             << "' after " << context << " (understated header count or trailing garbage)!" << endl;
        return false;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc != 2 && argc != 4) {
        cerr << "Usage: " << argv[0] << " <witness_file> [--expect-size <total_codewords>]" << endl;
        return 2;
    }
    bool check_expected = false;
    uint64_t expected_size = 0;
    if (argc == 4) {
        if (string(argv[2]) != "--expect-size") {
            cerr << "Usage: " << argv[0] << " <witness_file> [--expect-size <total_codewords>]" << endl;
            return 2;
        }
        try {
            size_t pos = 0;
            string arg3(argv[3]);
            expected_size = stoull(arg3, &pos);
            if (pos != arg3.size() || expected_size == 0) {
                cerr << "Error: invalid --expect-size value '" << arg3 << "'." << endl;
                return 2;
            }
        } catch (...) {
            cerr << "Error: invalid --expect-size value '" << argv[3] << "'." << endl;
            return 2;
        }
        check_expected = true;
    }

    ifstream fin(argv[1]);
    if (!fin) {
        cerr << "Error: cannot open " << argv[1] << endl;
        return 2;
    }

    string header;
    fin >> header;
    if (header == "CDC_EXPLICIT") {
        int q, n, d, k;
        size_t count;
        if (!(fin >> q >> n >> d >> k >> count)) {
            cerr << "Error: malformed CDC_EXPLICIT header." << endl;
            return 2;
        }
        if ((q != 2 && q != 3) || d % 2 != 0 || d <= 0 || k <= 0 || k > n || d > 2 * k || count == 0) {
            cerr << "Error: invalid CDC_EXPLICIT parameters." << endl;
            return 2;
        }
        vector<Mat> codes(count);
        for (size_t i = 0; i < count; ++i) {
            codes[i].rows = k;
            codes[i].cols = n;
            codes[i].q = q;
            codes[i].a.resize((size_t)k * (size_t)n);
            for (int r = 0; r < k; ++r) {
                string row_s;
                if (!(fin >> row_s)) {
                    cerr << "Error: unexpected EOF at codeword " << i << " row " << r << endl;
                    return 2;
                }
                if (!parse_row_string(row_s, n, q, &codes[i].a[(size_t)r * (size_t)n])) {
                    cerr << "Error: invalid row string '" << row_s << "' at codeword " << i << endl;
                    return 2;
                }
            }
        }
        if (!require_clean_eof(fin, "declared count " + to_string(count))) return 1;
        if (check_expected && (uint64_t)count != expected_size) {
            cerr << "FAIL [SIZE]: witness count " << count << " != expected " << expected_size << "!" << endl;
            return 1;
        }
        bool ok = verify_codeword_set(codes, q, n, d, k, "EXPLICIT");
        if (!ok) return 1;
        cout << "VERIFIED_OK: A_" << q << "(" << n << ", " << d << "; " << k << ") >= " << count << endl;
        return 0;
    } else if (header == "CDC_LMRD_SUPP") {
        int q, n, d, k, mrd_dim;
        size_t supp_count;
        if (!(fin >> q >> n >> d >> k >> mrd_dim >> supp_count)) {
            cerr << "Error: malformed CDC_LMRD_SUPP header." << endl;
            return 2;
        }
        if ((q != 2 && q != 3) || d % 2 != 0 || d <= 0 || k <= 0 || k >= n || d > 2 * k ||
            mrd_dim <= 0 || supp_count == 0) {
            cerr << "Error: invalid CDC_LMRD_SUPP parameters." << endl;
            return 2;
        }
        const int m = n - k;
        const int min_rk = d / 2;
        const int singleton_max_dim = max(k, m) * (min(k, m) - min_rk + 1);
        if (min_rk > min(k, m) || mrd_dim > singleton_max_dim) {
            cerr << "Error: mrd_dim " << mrd_dim << " exceeds Singleton bound " << singleton_max_dim << "." << endl;
            return 2;
        }
        uint64_t mrd_size = 1;
        for (int i = 0; i < mrd_dim; ++i) {
            if (mrd_size > numeric_limits<uint64_t>::max() / (uint64_t)q) {
                cerr << "Error: LMRD size overflow." << endl;
                return 2;
            }
            mrd_size *= (uint64_t)q;
        }
        if ((uint64_t)supp_count > numeric_limits<uint64_t>::max() - mrd_size) {
            cerr << "Error: total code size overflow." << endl;
            return 2;
        }
        const uint64_t total_size = mrd_size + (uint64_t)supp_count;

        vector<Mat> basis((size_t)mrd_dim);
        for (int i = 0; i < mrd_dim; ++i) {
            basis[i].rows = k;
            basis[i].cols = m;
            basis[i].q = q;
            basis[i].a.resize((size_t)k * (size_t)m);
            for (int r = 0; r < k; ++r) {
                string row_s;
                if (!(fin >> row_s) || !parse_row_string(row_s, m, q, &basis[i].a[(size_t)r * (size_t)m])) {
                    cerr << "Error: invalid MRD basis matrix " << i << " row " << r << endl;
                    return 2;
                }
            }
        }
        vector<Mat> supp(supp_count);
        for (size_t i = 0; i < supp_count; ++i) {
            supp[i].rows = k;
            supp[i].cols = n;
            supp[i].q = q;
            supp[i].a.resize((size_t)k * (size_t)n);
            for (int r = 0; r < k; ++r) {
                string row_s;
                if (!(fin >> row_s) || !parse_row_string(row_s, n, q, &supp[i].a[(size_t)r * (size_t)n])) {
                    cerr << "Error: invalid supplement codeword " << i << " row " << r << endl;
                    return 2;
                }
            }
        }
        if (!require_clean_eof(fin, "declared supp_count " + to_string(supp_count))) return 1;
        if (check_expected && total_size != expected_size) {
            cerr << "FAIL [SIZE]: total witness size " << total_size << " != expected " << expected_size << "!" << endl;
            return 1;
        }

        // 1) Exhaustively verify linear MRD code
        bool ok_mrd = (q == 2) ? verify_mrd_gf2(basis, k, m, min_rk)
                               : verify_mrd_gf3(basis, k, m, min_rk);
        if (!ok_mrd) return 1;

        // 2) Verify cross-distance condition: every supplement W has projection rank onto first k coords <= k - d/2
        const int max_proj_rk = k - d / 2;
        cout << "[CROSS] Verifying projection rank onto first " << k << " coords <= " << max_proj_rk
             << " (equivalently dim(W cap S) >= " << d / 2 << ") for all " << supp_count << " supplements..." << endl;
        for (size_t i = 0; i < supp_count; ++i) {
            Mat proj;
            proj.rows = k;
            proj.cols = k;
            proj.q = q;
            proj.a.resize((size_t)k * (size_t)k);
            for (int r = 0; r < k; ++r) {
                for (int c = 0; c < k; ++c) proj.at(r, c) = supp[i].at(r, c);
            }
            int prk = rref_inplace(proj);
            if (prk > max_proj_rk) {
                cerr << "FAIL [CROSS]: supplement " << i << " has left-projection rank " << prk
                     << " > " << max_proj_rk << " (may violate cross-distance to LMRD)!" << endl;
                return 1;
            }
        }
        cout << "[CROSS] PASS: all " << supp_count << " supplements have dim(W cap S) >= " << d / 2
             << ", proving dim(W cap U_M) <= " << max_proj_rk << " (distance >= " << d
             << ") for EVERY U_M in LMRD." << endl;

        // 3) Direct empirical cross-pair spot check (up to 1000 deterministic MRD codewords x first 500 supplements)
        size_t check_supp = min(supp_count, (size_t)500);
        int check_mrd = min(1000, (1 << min(mrd_dim, 10)));
        uint64_t cross_checked = 0;
        for (int mi = 0; mi < check_mrd; ++mi) {
            Mat U;
            U.rows = k;
            U.cols = n;
            U.q = q;
            U.a.assign((size_t)k * (size_t)n, 0);
            for (int r = 0; r < k; ++r) U.at(r, r) = 1;
            int tmp = mi;
            for (int b = 0; b < mrd_dim && tmp > 0; ++b) {
                int coef = tmp % q;
                tmp /= q;
                if (coef) {
                    for (int r = 0; r < k; ++r)
                        for (int c = 0; c < m; ++c)
                            U.at(r, k + c) = (U.at(r, k + c) + coef * basis[b].at(r, c)) % q;
                }
            }
            for (size_t si = 0; si < check_supp; ++si) {
                int rk = stacked_rank(U, supp[si]);
                if (rk < k + d / 2) {
                    cerr << "FAIL [CROSS_EXPLICIT]: MRD " << mi << " vs supp " << si << " stacked rank " << rk << endl;
                    return 1;
                }
                ++cross_checked;
            }
        }
        cout << "[CROSS_EXPLICIT] PASS: " << cross_checked << " explicit cross-pairs checked directly." << endl;

        // 4) Exhaustively verify supplement codewords internally
        bool ok_supp = verify_codeword_set(supp, q, n, d, k, "SUPPLEMENT");
        if (!ok_supp) return 1;

        cout << "VERIFIED_OK: A_" << q << "(" << n << ", " << d << "; " << k << ") >= " << total_size
             << " (" << mrd_size << " LMRD + " << supp_count << " explicit supplement)" << endl;
        return 0;
    } else {
        cerr << "Error: unknown witness header '" << header << "'" << endl;
        return 2;
    }
}
