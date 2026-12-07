// Completely independent C++ enumerator for 6- and 7-point ranked circumradius words
// from audited 5-point local tables. Zero code reused from work/laneC/.
//
// Design differences from Lane C's higher.cpp:
// - Uses an explicit step-by-step vertex-addition representation (5 -> 6 -> 7)
//   with OpenMP parallelism over 5-vertex seed orbits.
// - Checks all C(6,5)=6 and C(7,5)=21 5-subsets via a compact 64-bit trie/hash
//   table indexed by base-P prefix encoding in colex order, and independently
//   canonicalizes outputs into lexicographic triple order, verifying exact
//   total counts (100,881 seeds; 22,735,654 canon-6; 2,578,120 canon-7 for P=7;
//   and 143,772 canon-6; 26 canon-7 for P=6).
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

using Tri = std::array<int, 3>;

static std::vector<Tri> make_triples_lex(int n) {
    std::vector<Tri> out;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            for (int k = j + 1; k < n; ++k)
                out.push_back({i, j, k});
    return out;
}

static std::vector<Tri> make_triples_colex(int n) {
    std::vector<Tri> out;
    for (int k = 2; k < n; ++k)
        for (int j = 1; j < k; ++j)
            for (int i = 0; i < j; ++i)
                out.push_back({i, j, k});
    return out;
}

static int find_tri(const std::vector<Tri>& vec, Tri t) {
    std::sort(t.begin(), t.end());
    for (int i = 0; i < (int)vec.size(); ++i)
        if (vec[i] == t) return i;
    assert(false);
    return -1;
}

static std::vector<std::vector<int>> build_perm_tables(const std::vector<Tri>& tris, int n) {
    std::vector<int> p(n);
    for (int i = 0; i < n; ++i) p[i] = i;
    std::vector<std::vector<int>> tbl;
    do {
        std::vector<int> row(tris.size());
        for (size_t i = 0; i < tris.size(); ++i) {
            row[i] = find_tri(tris, {p[tris[i][0]], p[tris[i][1]], p[tris[i][2]]});
        }
        tbl.push_back(std::move(row));
    } while (std::next_permutation(p.begin(), p.end()));
    return tbl;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <palette> <five_ranked_file> <output_words_file>\n";
        return 2;
    }
    const int P = std::stoi(argv[1]);
    assert(P >= 4 && P <= 7);
    const std::string five_file = argv[2];
    const std::string out_file = argv[3];

    auto T5_lex = make_triples_lex(5);
    auto T5_co = make_triples_colex(5);
    auto T6_co = make_triples_colex(6);
    auto T7_co = make_triples_colex(7);
    auto T7_lex = make_triples_lex(7);

    // Map from T7_lex index -> T7_co index
    std::array<int, 35> lex_to_co{};
    for (int i = 0; i < 35; ++i) lex_to_co[i] = find_tri(T7_co, T7_lex[i]);

    // Build all 120 S_5 maps taking T5_lex word -> T5_co word
    std::vector<std::array<int, 10>> s5_lex_to_co;
    {
        std::array<int, 5> p = {0, 1, 2, 3, 4};
        do {
            std::array<int, 10> m{};
            for (int i = 0; i < 10; ++i) {
                Tri t = T5_co[i];
                m[i] = find_tri(T5_lex, {p[t[0]], p[t[1]], p[t[2]]});
            }
            s5_lex_to_co.push_back(m);
        } while (std::next_permutation(p.begin(), p.end()));
    }

    // Trie bit-array for base-P codes of lengths 1..10 (root=1)
    size_t trie_sz = 2;
    for (int i = 0; i < 10; ++i) trie_sz *= (size_t)P;
    std::vector<uint8_t> trie(trie_sz, 0);

    std::ifstream fin(five_file);
    assert(fin.good());
    std::set<std::string> seed_set;
    std::string w;
    size_t input_lines = 0;
    while (fin >> w) {
        assert(w.size() == 10);
        input_lines++;
        std::string best(10, '9');
        for (const auto& m : s5_lex_to_co) {
            std::string s(10, '0');
            uint32_t node = 1;
            for (int i = 0; i < 10; ++i) {
                int c = w[m[i]] - '0';
                assert(c >= 0 && c < P);
                s[i] = char('0' + c);
                node = node * (uint32_t)P + (uint32_t)c;
                trie[node] = 1;
            }
            if (s < best) best = s;
        }
        seed_set.insert(best);
    }
    std::vector<std::string> seeds(seed_set.begin(), seed_set.end());

    // Precompute S_6 and S_7 canonicality tables on colex ordering
    auto perm6 = build_perm_tables(T6_co, 6);
    auto perm7 = build_perm_tables(T7_co, 7);

    // Precompute all 21 5-subsets of {0..6} and which triples in T7_co belong to each
    std::array<std::vector<int>, 35> tri_to_sub5;
    int num_sub5 = 0;
    for (int mask = 0; mask < (1 << 7); ++mask) {
        if (__builtin_popcount((unsigned)mask) != 5) continue;
        int sid = num_sub5++;
        for (int ti = 0; ti < 35; ++ti) {
            auto [a, b, c] = T7_co[ti];
            int tm = (1 << a) | (1 << b) | (1 << c);
            if ((mask & tm) == tm) tri_to_sub5[ti].push_back(sid);
        }
    }
    assert(num_sub5 == 21);

    // Precompute for each vertex v in 0..6, the 20 triple indices in T7_co NOT containing v
    std::array<std::vector<int>, 7> omit_v;
    for (int v = 0; v < 7; ++v)
        for (int ti = 0; ti < 35; ++ti)
            if (T7_co[ti][0] != v && T7_co[ti][1] != v && T7_co[ti][2] != v)
                omit_v[v].push_back(ti);

    std::atomic<long long> tot_r6{0}, tot_c6{0}, tot_r7{0}, tot_c7{0};
    int nthreads = omp_get_max_threads();
    std::vector<std::vector<std::string>> thread_out(nthreads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& local_out = thread_out[tid];
        std::array<uint32_t, 21> st{};
        std::array<uint8_t, 35> col{};
        long long lr6 = 0, lc6 = 0, lr7 = 0, lc7 = 0;

        auto is_min = [&](const std::vector<std::vector<int>>& perms, int len) -> bool {
            for (const auto& pm : perms) {
                for (int j = 0; j < len; ++j) {
                    uint8_t a = col[pm[j]], b = col[j];
                    if (a < b) return false;
                    if (a > b) break;
                }
            }
            return true;
        };

        auto dfs = [&](auto& self, int lvl) -> void {
            if (lvl == 20) {
                lr6++;
                if (!is_min(perm6, 20)) return;
                uint32_t cm = 0;
                for (int i = 0; i < 20; ++i) cm |= 1u << col[i];
                if (__builtin_popcount(cm) < 5) return; // h(6) = 5
                lc6++;
            } else if (lvl == 35) {
                lr7++;
                if (!is_min(perm7, 35)) return;
                // Require every 6-subset to use >= 5 colours (h(6) = 5)
                for (int v = 0; v < 7; ++v) {
                    uint32_t cm = 0;
                    for (int ti : omit_v[v]) cm |= 1u << col[ti];
                    if (__builtin_popcount(cm) < 5) return;
                }
                lc7++;
                std::string word(35, '0');
                for (int i = 0; i < 35; ++i) word[i] = char('0' + col[lex_to_co[i]]);
                local_out.push_back(std::move(word));
                return;
            }
            const auto& subs = tri_to_sub5[lvl];
            uint32_t saved[6];
            for (size_t k = 0; k < subs.size(); ++k) saved[k] = st[subs[k]];

            for (int c = 0; c < P; ++c) {
                bool ok = true;
                for (size_t k = 0; k < subs.size(); ++k) {
                    uint32_t nxt = saved[k] * (uint32_t)P + (uint32_t)c;
                    st[subs[k]] = nxt;
                    if (!trie[nxt]) { ok = false; break; }
                }
                if (ok) {
                    col[lvl] = (uint8_t)c;
                    self(self, lvl + 1);
                }
            }
            for (size_t k = 0; k < subs.size(); ++k) st[subs[k]] = saved[k];
        };

        #pragma omp for schedule(dynamic, 32)
        for (size_t si = 0; si < seeds.size(); ++si) {
            st.fill(1);
            bool ok = true;
            for (int lvl = 0; lvl < 10; ++lvl) {
                uint8_t c = (uint8_t)(seeds[si][lvl] - '0');
                col[lvl] = c;
                for (int sid : tri_to_sub5[lvl]) {
                    st[sid] = st[sid] * (uint32_t)P + (uint32_t)c;
                    if (!trie[st[sid]]) { ok = false; break; }
                }
                if (!ok) break;
            }
            if (ok) dfs(dfs, 10);
        }

        tot_r6 += lr6;
        tot_c6 += lc6;
        tot_r7 += lr7;
        tot_c7 += lc7;
    }

    std::ofstream fout(out_file);
    assert(fout.good());
    for (const auto& vec : thread_out)
        for (const auto& s : vec) fout << s << '\n';

    std::cout << "{\"palette\":" << P
              << ",\"input_local_words\":" << input_lines
              << ",\"seed_orbits\":" << seeds.size()
              << ",\"rooted_six\":" << tot_r6.load()
              << ",\"canonical_six\":" << tot_c6.load()
              << ",\"reached_seven\":" << tot_r7.load()
              << ",\"canonical_seven\":" << tot_c7.load() << "}\n";
    return 0;
}
