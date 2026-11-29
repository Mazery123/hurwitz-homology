// C++ backend for the minimal-resolution solver (see hurwitz_homology/resolution.py).
//
// Same algorithm as the Python reference: build a minimal free resolution of k
// over the signed quantum shuffle algebra weight by weight, sector by sector,
// in the defect strip w - p <= max_degree.  Words are base-|c| integers, the
// braided shuffle product is memoized, and linear algebra mod p uses sparse
// echelon forms with dense accumulators.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace py = pybind11;
using u32 = uint32_t;
using u64 = uint64_t;

namespace {

struct Word {
    u32 len;
    u64 code;
    bool operator==(const Word& o) const { return len == o.len && code == o.code; }
};

inline u64 mix(u64 x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33; return x;
}

struct WordPairHash {
    size_t operator()(const std::pair<Word, Word>& p) const {
        return mix(p.first.code * 31 + p.first.len) ^ (mix(p.second.code * 37 + p.second.len) << 1);
    }
};
struct WordGenHash {
    size_t operator()(const std::pair<Word, int>& p) const {
        return mix(p.first.code * 41 + p.first.len) ^ mix(static_cast<u64>(p.second) + 0x9e3779b97f4a7c15ULL);
    }
};

using Sparse = std::vector<std::pair<int, u32>>;  // sorted by index
using Basis = std::vector<std::pair<Word, int>>;
using BasisIndex = std::unordered_map<std::pair<Word, int>, int, WordGenHash>;

struct Term { Word u; int f; u32 c; };
struct Gen { int p, weight, key; std::vector<Term> diff; };

class Engine {
  public:
    Engine(int nelem, std::vector<std::vector<int>> conj, std::vector<int> elem_group,
           std::vector<std::vector<int>> gmul, std::vector<int> ginv, std::vector<int> color,
           int ncolors, u64 prime, int max_degree)
        : m_(nelem), conj_(std::move(conj)), elem_group_(std::move(elem_group)),
          gmul_(std::move(gmul)), ginv_(std::move(ginv)), color_(std::move(color)),
          ncolors_(ncolors), P_(prime), J_(max_degree) {
        if (m_ < 1) throw std::invalid_argument("empty rack");
        if (P_ < 2 || P_ >= (1ULL << 32)) throw std::invalid_argument("prime must be < 2^32");
        pw_.push_back(1);
        std::vector<int> id(1 + ncolors_, 0);
        identity_key_ = intern(id);
        for (int x = 0; x < m_; ++x) {
            std::vector<int> k(1 + ncolors_, 0);
            k[0] = elem_group_[x];
            k[1 + color_[x]] = 1;
            letter_key_.push_back(intern(k));
        }
        keys_by_len_.push_back({identity_key_});
        gens_.push_back(Gen{0, 0, identity_key_, {}});
        gens_by_p_.push_back({0});
    }

    std::vector<long long> extend(int n) {
        if (n != done_ + 1) throw std::invalid_argument("extend must be called with n = done + 1");
        while ((int)keys_by_len_.size() <= n) {
            std::vector<int> next;
            for (int k : keys_by_len_.back())
                for (int x = 0; x < m_; ++x) next.push_back(key_mul(k, letter_key_[x]));
            std::sort(next.begin(), next.end());
            next.erase(std::unique(next.begin(), next.end()), next.end());
            keys_by_len_.push_back(std::move(next));
        }
        while ((int)gens_by_p_.size() <= n) gens_by_p_.emplace_back();
        std::vector<long long> row(std::min(J_, n - 1) + 1, 0);
        for (int key : keys_by_len_[n])
            for (int p = std::max(1, n - J_); p <= n; ++p) row[n - p] += new_generators(p, n, key);
        done_ = n;
        return row;
    }

    size_t num_generators() const { return gens_.size(); }

  private:
    int m_;
    std::vector<std::vector<int>> conj_;
    std::vector<int> elem_group_;
    std::vector<std::vector<int>> gmul_;
    std::vector<int> ginv_, color_;
    int ncolors_;
    u64 P_;
    int J_;
    int done_ = 0;
    std::vector<u64> pw_;

    // -- grading keys ------------------------------------------------------
    std::map<std::vector<int>, int> key_id_;
    std::vector<std::vector<int>> keys_;
    int identity_key_;
    std::vector<int> letter_key_;
    std::unordered_map<u64, int> mul_cache_, rdiv_cache_;
    std::vector<std::vector<int>> keys_by_len_;

    int intern(const std::vector<int>& k) {
        auto it = key_id_.find(k);
        if (it != key_id_.end()) return it->second;
        int id = (int)keys_.size();
        keys_.push_back(k);
        key_id_.emplace(k, id);
        return id;
    }
    int key_mul(int a, int b) {
        u64 h = (static_cast<u64>(a) << 32) | static_cast<u32>(b);
        auto it = mul_cache_.find(h);
        if (it != mul_cache_.end()) return it->second;
        std::vector<int> k(1 + ncolors_);
        k[0] = gmul_[keys_[a][0]][keys_[b][0]];
        for (int i = 1; i <= ncolors_; ++i) k[i] = keys_[a][i] + keys_[b][i];
        int r = intern(k);
        mul_cache_.emplace(h, r);
        return r;
    }
    int key_rdiv(int total, int right) {  // k with k * right == total, or -1
        u64 h = (static_cast<u64>(total) << 32) | static_cast<u32>(right);
        auto it = rdiv_cache_.find(h);
        if (it != rdiv_cache_.end()) return it->second;
        std::vector<int> k(1 + ncolors_);
        int r = 0;
        for (int i = 1; i <= ncolors_; ++i) {
            k[i] = keys_[total][i] - keys_[right][i];
            if (k[i] < 0) r = -1;
        }
        if (r == 0) {
            k[0] = gmul_[keys_[total][0]][ginv_[keys_[right][0]]];
            r = intern(k);
        }
        rdiv_cache_.emplace(h, r);
        return r;
    }

    // -- words -------------------------------------------------------------
    std::vector<std::vector<int>> code_key_;  // per length: key of every code
    std::vector<std::unordered_map<int, std::vector<u64>>> words_by_key_;
    const std::vector<u64> empty_;

    u64 power(u32 L) {
        while (pw_.size() <= L) {
            u64 last = pw_.back();
            if (last > (1ULL << 62) / static_cast<u64>(m_)) throw std::overflow_error("words too long for 64-bit encoding");
            pw_.push_back(last * m_);
        }
        return pw_[L];
    }
    const std::vector<u64>& words(u32 L, int key) {
        while (code_key_.size() <= L) {
            u32 len = (u32)code_key_.size();
            if (len == 0) {
                code_key_.push_back({identity_key_});
            } else {
                u64 total = power(len);
                if (total > 400000000ULL) throw std::overflow_error("too many words; lower max_degree");
                const auto& prev = code_key_[len - 1];
                std::vector<int> cur(total);
                for (u64 c = 0; c < total; ++c) cur[c] = key_mul(prev[c / m_], letter_key_[c % m_]);
                code_key_.push_back(std::move(cur));
            }
            std::unordered_map<int, std::vector<u64>> groups;
            const auto& ck = code_key_.back();
            for (u64 c = 0; c < ck.size(); ++c) groups[ck[c]].push_back(c);
            words_by_key_.push_back(std::move(groups));
        }
        auto it = words_by_key_[L].find(key);
        return it == words_by_key_[L].end() ? empty_ : it->second;
    }

    // -- braided shuffle product --------------------------------------------
    std::unordered_map<std::pair<Word, Word>, std::vector<std::pair<Word, u32>>, WordPairHash> mul_memo_;

    Word conj_word(Word u, int y) {
        u64 code = 0, scale = 1, c = u.code;
        for (u32 i = 0; i < u.len; ++i) {
            int x = (int)(c % m_);
            c /= m_;
            code += static_cast<u64>(conj_[x][y]) * scale;
            scale *= m_;
        }
        return Word{u.len, code};
    }

    const std::vector<std::pair<Word, u32>>& mul(Word u, Word v) {
        auto key = std::make_pair(u, v);
        auto it = mul_memo_.find(key);
        if (it != mul_memo_.end()) return it->second;
        std::vector<std::pair<Word, u32>> res;
        if (u.len == 0) {
            res.push_back({v, 1});
        } else if (v.len == 0) {
            res.push_back({u, 1});
        } else {
            u32 L = u.len + v.len;
            power(L);
            std::unordered_map<u64, u64> out;
            u64 pu = pw_[u.len - 1], pv = pw_[v.len - 1];
            u64 u0 = u.code / pu;
            Word utail{u.len - 1, u.code % pu};
            for (const auto& wc : mul(utail, v)) {
                u64& slot = out[u0 * pw_[wc.first.len] + wc.first.code];
                slot = (slot + wc.second) % P_;
            }
            int v1 = (int)(v.code / pv);
            Word vtail{v.len - 1, v.code % pv};
            Word uc = conj_word(u, v1);
            bool neg = (u.len % 2) == 1;
            for (const auto& wc : mul(uc, vtail)) {
                u64& slot = out[static_cast<u64>(v1) * pw_[wc.first.len] + wc.first.code];
                u64 c = neg ? (P_ - wc.second) % P_ : wc.second;
                slot = (slot + c) % P_;
            }
            res.reserve(out.size());
            for (const auto& kv : out)
                if (kv.second) res.push_back({Word{L, kv.first}, (u32)kv.second});
        }
        return mul_memo_.emplace(key, std::move(res)).first->second;
    }

    // -- modular arithmetic ------------------------------------------------
    u64 inv(u64 a) const {
        u64 r = 1, e = P_ - 2;
        a %= P_;
        while (e) {
            if (e & 1) r = r * a % P_;
            a = a * a % P_;
            e >>= 1;
        }
        return r;
    }

    // Echelon form: pivot row index -> normalized sparse vector (leading 1).
    struct Echelon {
        std::vector<int> pivot_of;  // -1 if none
        std::vector<Sparse> vecs;
        std::vector<Sparse> combos;  // optional tracking
        explicit Echelon(int n) : pivot_of(n, -1) {}
    };

    // Reduce dense x against ech (tracking combo if given).  Returns the first
    // non-pivot nonzero index, or -1 if x reduced to zero.
    int reduce(Echelon& ech, std::vector<u64>& x, std::vector<u64>* combo) {
        int n = (int)x.size();
        for (int r = 0; r < n; ++r) {
            if (!x[r]) continue;
            int pv = ech.pivot_of[r];
            if (pv < 0) return r;
            u64 c = x[r];
            for (const auto& e : ech.vecs[pv]) x[e.first] = (x[e.first] + (P_ - c) * e.second) % P_;
            if (combo)
                for (const auto& e : ech.combos[pv])
                    (*combo)[e.first] = ((*combo)[e.first] + (P_ - c) * e.second) % P_;
        }
        return -1;
    }
    void add_pivot(Echelon& ech, int r, const std::vector<u64>& x, const std::vector<u64>* combo) {
        u64 s = inv(x[r]);
        Sparse v;
        for (int i = r; i < (int)x.size(); ++i)
            if (x[i]) v.push_back({i, (u32)(x[i] * s % P_)});
        ech.pivot_of[r] = (int)ech.vecs.size();
        ech.vecs.push_back(std::move(v));
        if (combo) {
            Sparse cv;
            for (int i = 0; i < (int)combo->size(); ++i)
                if ((*combo)[i]) cv.push_back({i, (u32)((*combo)[i] * s % P_)});
            ech.combos.push_back(std::move(cv));
        }
    }

    Basis basis(int q, int n, int key) {
        Basis b;
        if (q >= (int)gens_by_p_.size()) return b;
        for (int f : gens_by_p_[q]) {
            const Gen& g = gens_[f];
            if (g.weight >= n) continue;
            int uk = key_rdiv(key, g.key);
            if (uk < 0) continue;
            u32 L = (u32)(n - g.weight);
            for (u64 code : words(L, uk)) b.push_back({Word{L, code}, f});
        }
        return b;
    }

    // Column D([u] f) as (target, coeff) pairs; target indices assigned lazily if allowed.
    void column(const std::pair<Word, int>& be, BasisIndex& index, bool lazy, std::vector<u64>& x) {
        for (const Term& t : gens_[be.second].diff) {
            for (const auto& wc : mul(be.first, t.u)) {
                auto tgt = std::make_pair(wc.first, t.f);
                auto it = index.find(tgt);
                int r;
                if (it == index.end()) {
                    if (!lazy) throw std::logic_error("boundary left the target basis");
                    r = (int)index.size();
                    index.emplace(tgt, r);
                } else {
                    r = it->second;
                }
                if (r >= (int)x.size()) x.resize(r + 1, 0);
                x[r] = (x[r] + static_cast<u64>(t.c) * wc.second) % P_;
            }
        }
    }

    long long new_generators(int p, int n, int key) {
        Basis c_prev = basis(p - 1, n, key);
        if (c_prev.empty()) return 0;
        int dim = (int)c_prev.size();
        BasisIndex prev_index;
        prev_index.reserve(dim * 2);
        for (int i = 0; i < dim; ++i) prev_index.emplace(c_prev[i], i);

        // Cycles: kernel of D_{p-1} : C_{p-1} -> C_{p-2}.
        std::vector<Sparse> kernel;
        if (p - 1 == 0) {
            for (int j = 0; j < dim; ++j) kernel.push_back({{j, 1}});
        } else {
            BasisIndex tgt;
            std::vector<std::vector<u64>> cols(dim);
            for (int j = 0; j < dim; ++j) column(c_prev[j], tgt, true, cols[j]);
            int ntgt = (int)tgt.size();
            Echelon ech(ntgt);
            std::vector<u64> combo(dim);
            for (int j = 0; j < dim; ++j) {
                std::vector<u64>& x = cols[j];
                x.resize(ntgt, 0);
                std::fill(combo.begin(), combo.end(), 0);
                combo[j] = 1;
                int r = reduce(ech, x, &combo);
                if (r < 0) {
                    Sparse k;
                    for (int i = 0; i < dim; ++i)
                        if (combo[i]) k.push_back({i, (u32)combo[i]});
                    kernel.push_back(std::move(k));
                } else {
                    add_pivot(ech, r, x, &combo);
                }
                std::vector<u64>().swap(x);
            }
        }
        if (kernel.empty()) return 0;

        // Boundaries: image of D_p : C_p -> C_{p-1}.
        Basis c_cur = basis(p, n, key);
        Echelon im(dim);
        long long rank = 0;
        std::vector<u64> x(dim);
        for (const auto& be : c_cur) {
            std::fill(x.begin(), x.end(), 0);
            column(be, prev_index, false, x);
            int r = reduce(im, x, nullptr);
            if (r >= 0) {
                add_pivot(im, r, x, nullptr);
                ++rank;
            }
        }
        long long count = (long long)kernel.size() - rank;
        if (count < 0) throw std::logic_error("image larger than kernel: d^2 != 0");
        if (count == 0) return 0;

        long long added = 0;
        for (const Sparse& k : kernel) {
            if (added == count) break;
            std::fill(x.begin(), x.end(), 0);
            for (const auto& e : k) x[e.first] = e.second;
            int r = reduce(im, x, nullptr);
            if (r < 0) continue;
            add_pivot(im, r, x, nullptr);
            Gen g{p, n, key, {}};
            for (int i = 0; i < dim; ++i)
                if (x[i]) g.diff.push_back(Term{c_prev[i].first, c_prev[i].second, (u32)x[i]});
            gens_by_p_[p].push_back((int)gens_.size());
            gens_.push_back(std::move(g));
            ++added;
        }
        if (added != count) throw std::logic_error("failed to find enough new cycles");
        return count;
    }

    std::vector<Gen> gens_;
    std::vector<std::vector<int>> gens_by_p_;
};

}  // namespace

PYBIND11_MODULE(_core, mod) {
    mod.doc() = "C++ backend for hurwitz_homology's minimal resolution";
    py::class_<Engine>(mod, "Engine")
        .def(py::init<int, std::vector<std::vector<int>>, std::vector<int>, std::vector<std::vector<int>>,
                      std::vector<int>, std::vector<int>, int, u64, int>(),
             py::arg("nelem"), py::arg("conj"), py::arg("elem_group"), py::arg("gmul"), py::arg("ginv"),
             py::arg("color"), py::arg("ncolors"), py::arg("prime"), py::arg("max_degree"))
        .def("extend", &Engine::extend, py::arg("n"), py::call_guard<py::gil_scoped_release>())
        .def("num_generators", &Engine::num_generators);
}
