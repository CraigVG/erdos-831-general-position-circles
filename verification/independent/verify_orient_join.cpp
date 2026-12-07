// Completely independent C++ orientation joiner for 7-point words.
// Zero code reused from work/laneC/orientation_join.cpp.
//
// Reads:
//   1) A flat table of audited 5-point ranked words and their 15-bit sign masks
//      (bits 0..9 = CCW orientations O(t)>0, bits 10..14 = lifted dets D(q)>0).
//   2) A list of 7-point words (35-char strings in lex triple order).
// Joins all 21 5-point restrictions using MRV backtracking, fixing global
// reflection symmetry O(0,1,2) > 0, and outputs every surviving word and its
// exact set of compatible (used, value) masks (or '*' if > 32).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using u128 = unsigned __int128;

static std::vector<std::vector<int>> make_combs(int n, int k) {
    std::vector<int> v(k);
    for (int i = 0; i < k; ++i) v[i] = i;
    std::vector<std::vector<int>> res;
    while (true) {
        res.push_back(v);
        int j = k - 1;
        while (j >= 0 && v[j] == n - k + j) --j;
        if (j < 0) break;
        v[j]++;
        for (int i = j + 1; i < k; ++i) v[i] = v[i - 1] + 1;
    }
    return res;
}

static int find_comb(const std::vector<std::vector<int>>& all, std::vector<int> v) {
    std::sort(v.begin(), v.end());
    for (size_t i = 0; i < all.size(); ++i)
        if (all[i] == v) return (int)i;
    assert(false);
    return -1;
}

struct Sub5Map {
    std::array<int, 10> tri_idx7{};
    std::array<int, 15> bit_pos7{};
    u128 field_mask = 0;
    std::vector<u128> lut; // size 32768
};

struct MaskEntry {
    int count = -1; // -1 = wildcard
    uint32_t offset = 0;
};

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: " << argv[0] << " <signs_table> <words_7_file> <output_masks_file>\n";
        return 2;
    }
    const auto T5 = make_combs(5, 3);
    const auto Q5 = make_combs(5, 4);
    const auto T7 = make_combs(7, 3);
    const auto Q7 = make_combs(7, 4);
    const auto S7_5 = make_combs(7, 5);
    assert(T5.size() == 10 && Q5.size() == 5 && T7.size() == 35 && Q7.size() == 35 && S7_5.size() == 21);

    // Precompute the 21 5-subset projections from 15 local bits -> 70 global bits
    std::vector<Sub5Map> subs(21);
    for (int s = 0; s < 21; ++s) {
        const auto& verts = S7_5[s];
        for (int i = 0; i < 10; ++i) {
            std::vector<int> gt = {verts[T5[i][0]], verts[T5[i][1]], verts[T5[i][2]]};
            int idx7 = find_comb(T7, gt);
            subs[s].tri_idx7[i] = idx7;
            subs[s].bit_pos7[i] = idx7;
            subs[s].field_mask |= (u128(1) << idx7);
        }
        for (int i = 0; i < 5; ++i) {
            std::vector<int> gq = {verts[Q5[i][0]], verts[Q5[i][1]], verts[Q5[i][2]], verts[Q5[i][3]]};
            int idx7 = 35 + find_comb(Q7, gq);
            subs[s].bit_pos7[10 + i] = idx7;
            subs[s].field_mask |= (u128(1) << idx7);
        }
        subs[s].lut.assign(1 << 15, 0);
        for (int m = 1; m < (1 << 15); ++m) {
            int lsb = __builtin_ctz((unsigned)m);
            subs[s].lut[m] = subs[s].lut[m & (m - 1)] | (u128(1) << subs[s].bit_pos7[lsb]);
        }
    }

    // Precompute all 120 S_5 permutation sign transports
    struct Perm5 {
        std::array<int, 10> tri_src{};
        std::array<int, 15> bit_src{};
        uint16_t flip_mask = 0;
    };
    std::vector<Perm5> perms5;
    {
        std::array<int, 5> p = {0, 1, 2, 3, 4};
        do {
            Perm5 pm;
            for (int i = 0; i < 10; ++i) {
                std::vector<int> img = {p[T5[i][0]], p[T5[i][1]], p[T5[i][2]]};
                int parity = 0;
                for (int a = 0; a < 3; ++a)
                    for (int b = a + 1; b < 3; ++b)
                        if (img[a] > img[b]) parity ^= 1;
                int src = find_comb(T5, img);
                pm.tri_src[i] = src;
                pm.bit_src[i] = src;
                if (parity) pm.flip_mask |= (uint16_t)(1u << i);
            }
            for (int i = 0; i < 5; ++i) {
                std::vector<int> img = {p[Q5[i][0]], p[Q5[i][1]], p[Q5[i][2]], p[Q5[i][3]]};
                int parity = 0;
                for (int a = 0; a < 4; ++a)
                    for (int b = a + 1; b < 4; ++b)
                        if (img[a] > img[b]) parity ^= 1;
                int src = 10 + find_comb(Q5, img);
                pm.bit_src[10 + i] = src;
                if (parity) pm.flip_mask |= (uint16_t)(1u << (10 + i));
            }
            perms5.push_back(pm);
        } while (std::next_permutation(p.begin(), p.end()));
    }

    // Load 5-point sign table and expand under S_5 + global reflection (XOR 0x7fff)
    std::unordered_map<uint32_t, MaskEntry> db;
    std::vector<uint16_t> pool;
    {
        std::ifstream f(argv[1]);
        assert(f.good());
        std::string line;
        while (std::getline(f, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            std::string w;
            int cnt;
            iss >> w >> cnt;
            assert(w.size() == 10);
            std::vector<uint16_t> ms;
            int x;
            while (iss >> x) ms.push_back((uint16_t)x);
            assert(cnt < 0 || (int)ms.size() == cnt);

            for (const auto& pm : perms5) {
                uint32_t key = 0;
                for (int i = 0; i < 10; ++i) key = (key << 3) | (uint32_t)(w[pm.tri_src[i]] - '0');
                auto it = db.find(key);
                if (it != db.end() && (it->second.count >= 0 || cnt < 0)) continue;
                MaskEntry ent;
                if (cnt < 0) {
                    ent.count = -1;
                    ent.offset = 0;
                } else {
                    ent.offset = (uint32_t)pool.size();
                    ent.count = 2 * cnt;
                    for (uint16_t s : ms) {
                        uint16_t mapped = pm.flip_mask;
                        for (int bit = 0; bit < 15; ++bit) {
                            if ((s >> pm.bit_src[bit]) & 1u) mapped ^= (uint16_t)(1u << bit);
                        }
                        pool.push_back(mapped);
                        pool.push_back((uint16_t)(mapped ^ 0x7fffu));
                    }
                }
                db[key] = ent;
            }
        }
    }

    // Read all 7-point words
    std::vector<std::string> words;
    {
        std::ifstream f(argv[2]);
        assert(f.good());
        std::string w;
        while (f >> w) {
            assert(w.size() == 35);
            words.push_back(std::move(w));
        }
    }

    int nthreads = omp_get_max_threads();
    std::vector<std::vector<std::string>> out_lines(nthreads);

    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        auto& loc = out_lines[tid];
        std::array<MaskEntry, 21> entries{};
        std::set<std::pair<u128, u128>> sols;

        auto solve_word = [&](const std::string& w) {
            uint32_t active = 0;
            for (int s = 0; s < 21; ++s) {
                uint32_t seen_cols = 0;
                for (int i = 0; i < 10; ++i) seen_cols |= 1u << (w[subs[s].tri_idx7[i]] - '0');
                uint32_t key = 0;
                for (int i = 0; i < 10; ++i) {
                    int c = w[subs[s].tri_idx7[i]] - '0';
                    int rk = __builtin_popcount(seen_cols & ((1u << c) - 1u));
                    key = (key << 3) | (uint32_t)rk;
                }
                auto it = db.find(key);
                assert(it != db.end()); // Every 5-subset of an enumerated 7-word MUST be in db!
                entries[s] = it->second;
                if (entries[s].count == 0) return;
                if (entries[s].count > 0) active |= (1u << s);
            }

            sols.clear();
            auto rec = [&](auto& self, u128 used, u128 val, uint32_t rem) -> bool {
                if (!rem) {
                    sols.emplace(used, val);
                    return sols.size() > 32;
                }
                int pick = -1, best_cnt = 1000000;
                for (uint32_t m = rem; m; m &= m - 1) {
                    int s = __builtin_ctz(m);
                    u128 ov = used & subs[s].field_mask;
                    const auto& ent = entries[s];
                    if (!ov && ent.count >= best_cnt) continue;
                    int cnt = 0;
                    for (int j = 0; j < ent.count; ++j) {
                        u128 gl = subs[s].lut[pool[ent.offset + j]];
                        if (!((gl ^ val) & ov)) {
                            if (++cnt >= best_cnt) break;
                        }
                    }
                    if (cnt == 0) return false;
                    if (cnt < best_cnt) { best_cnt = cnt; pick = s; }
                }
                assert(pick >= 0);
                u128 ov = used & subs[pick].field_mask;
                const auto& ent = entries[pick];
                for (int j = 0; j < ent.count; ++j) {
                    u128 gl = subs[pick].lut[pool[ent.offset + j]];
                    if (!((gl ^ val) & ov)) {
                        if (self(self, used | subs[pick].field_mask, val | gl, rem ^ (1u << pick)))
                            return true;
                    }
                }
                return false;
            };

            // Fix O(0,1,2) > 0 (bit 0 = 1)
            rec(rec, u128(1), u128(1), active);
            if (!sols.empty()) {
                std::ostringstream oss;
                oss << w;
                if (sols.size() > 32) {
                    oss << " *";
                } else {
                    for (auto [u, v] : sols) {
                        oss << ' ' << std::hex
                            << (uint64_t)(u >> 64) << ',' << (uint64_t)u << ','
                            << (uint64_t)(v >> 64) << ',' << (uint64_t)v << std::dec;
                    }
                }
                loc.push_back(oss.str());
            }
        };

        #pragma omp for schedule(dynamic, 1024)
        for (size_t i = 0; i < words.size(); ++i) solve_word(words[i]);
    }

    std::ofstream fout(argv[3]);
    assert(fout.good());
    size_t kept = 0;
    for (const auto& vec : out_lines) {
        kept += vec.size();
        for (const auto& ln : vec) fout << ln << '\n';
    }
    std::cout << "{\"input_words\":" << words.size() << ",\"surviving_oriented_words\":" << kept << "}\n";
    return 0;
}
