#pragma once

#include <cstdint>
#include <hexl/hexl.hpp>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SubringFDFB {

inline std::uint64_t AddMod(std::uint64_t x, std::uint64_t y, std::uint64_t Q) {
    return x >= Q - y ? x - (Q - y) : x + y;
}

inline std::uint64_t SubMod(std::uint64_t x, std::uint64_t y, std::uint64_t Q) {
    return x >= y ? x - y : x + Q - y;
}

inline std::uint64_t NegMod(std::uint64_t x, std::uint64_t Q) {
    return x == 0 ? 0 : Q - x;
}

enum class Form { Coeff, NTT };

// Cyclotomic ring R_Q = Z_Q[X]/(X^N + 1).
class Ring {
public:
    Ring() = default;

    Ring(int deg, std::uint64_t mod) {
        if (deg < 2 || (deg & (deg - 1)) != 0 || mod < 3 || (mod & 1) == 0 || (mod >> 62) != 0)
            throw std::invalid_argument("invalid Ring degree or modulus");
        impl = std::make_shared<const Data>(deg, mod);
    }

    explicit operator bool() const {
        return static_cast<bool>(impl);
    }

    int degree() const { return state().N; }
    std::uint64_t modulus() const { return state().Q; }
    int modulus_bits() const { return state().Q_bits; }

    void ForwardNTT(std::uint64_t* data) const {
        state().ntt.ComputeForward(data, data, 1, 1);
    }

    void InverseNTT(std::uint64_t* data) const {
        state().ntt.ComputeInverse(data, data, 1, 1);
    }

    void AddModVec(std::uint64_t* dst, const std::uint64_t* lhs, const std::uint64_t* rhs) const {
        const Data& s = state();
        intel::hexl::EltwiseAddMod(dst, lhs, rhs, s.N, s.Q);
    }

    void SubModVec(std::uint64_t* dst, const std::uint64_t* lhs, const std::uint64_t* rhs) const {
        const Data& s = state();
        intel::hexl::EltwiseSubMod(dst, lhs, rhs, s.N, s.Q);
    }

    void MulModVec(std::uint64_t* dst, const std::uint64_t* lhs, const std::uint64_t* rhs) const {
        const Data& s = state();
        intel::hexl::EltwiseMultMod(dst, lhs, rhs, s.N, s.Q, 1);
    }

    // Reduce x mod Q for x < 2^(Q_bits + 63), used after 128-bit accumulation.
    std::uint64_t BarrettReduce(__uint128_t x) const {
        const Data& s = state();
        const auto x_hi = std::uint64_t(x >> (s.Q_bits - 1));
        const auto q_est = std::uint64_t((__uint128_t(x_hi) * s.barrett_mu) >> 64);
        std::uint64_t rem = std::uint64_t(x) - q_est * s.Q;
        if (rem >= 2 * s.Q) rem -= 2 * s.Q;
        if (rem >= s.Q) rem -= s.Q;
        return rem;
    }

    friend bool SameRing(const Ring& a, const Ring& b) {
        if (!a.impl || !b.impl) return false;
        return a.impl == b.impl || (a.impl->N == b.impl->N && a.impl->Q == b.impl->Q);
    }

private:
    static int BitLength(std::uint64_t x) {
        int b = 0;
        while (x != 0) {
            x >>= 1;
            ++b;
        }
        return b;
    }

    struct Data {
        int N;
        std::uint64_t Q;
        int Q_bits;
        std::uint64_t barrett_mu;
        mutable intel::hexl::NTT ntt;

        Data(int deg, std::uint64_t mod)
            : N(deg),
              Q(mod),
              Q_bits(BitLength(mod)),
              barrett_mu(std::uint64_t((__uint128_t{1} << (Q_bits + 63)) / mod)),
              ntt(deg, mod) {}
    };

    const Data& state() const {
        if (!impl) throw std::logic_error("uninitialized Ring");
        return *impl;
    }

    std::shared_ptr<const Data> impl;
};

// Polynomial in R_Q tagged with its current form (Coeff or NTT).
class RingElement {
public:
    RingElement() = default;

    explicit RingElement(const Ring& r, Form f = Form::Coeff)
        : base_ring(r), repr(f), values(r.degree(), 0) {}

    RingElement(const Ring& r, std::vector<std::uint64_t> vals, Form f = Form::Coeff)
        : base_ring(r), repr(f), values(std::move(vals)) {
        if (static_cast<int>(values.size()) != r.degree())
            throw std::invalid_argument("RingElement size does not match Ring degree");
        const std::uint64_t Q = r.modulus();
        for (auto& x : values) x %= Q;
    }

    int degree() const { return static_cast<int>(values.size()); }
    bool empty() const { return values.empty(); }
    Form form() const { return repr; }
    bool is_coeff() const { return repr == Form::Coeff; }
    bool is_ntt() const { return repr == Form::NTT; }

    const Ring& ring() const {
        if (!base_ring) throw std::logic_error("uninitialized RingElement");
        return base_ring;
    }

    void SetForm(Form f) {
        repr = f;
    }

    std::uint64_t operator[](int i) const { return values[i]; }
    std::uint64_t& operator[](int i) { return values[i]; }

    const std::uint64_t* data() const { return values.data(); }
    std::uint64_t* data() { return values.data(); }

    bool operator==(const RingElement& rhs) const {
        if (!base_ring || !rhs.base_ring) {
            return !base_ring && !rhs.base_ring && repr == rhs.repr && values == rhs.values;
        }
        return SameRing(base_ring, rhs.base_ring) && repr == rhs.repr && values == rhs.values;
    }

    bool operator!=(const RingElement& rhs) const {
        return !(*this == rhs);
    }

    void ToNTT() {
        if (repr != Form::Coeff)
            throw std::logic_error("RingElement::ToNTT requires Coeff form");
        ring().ForwardNTT(values.data());
        repr = Form::NTT;
    }

    void ToCoeff() {
        if (repr != Form::NTT)
            throw std::logic_error("RingElement::ToCoeff requires NTT form");
        ring().InverseNTT(values.data());
        repr = Form::Coeff;
    }

    RingElement& operator+=(const RingElement& rhs) {
        const Ring& r = ring();
        if (!SameRing(r, rhs.base_ring))
            throw std::invalid_argument("RingElement::operator+= ring mismatch");
        if (repr != rhs.repr)
            throw std::logic_error("RingElement::operator+= form mismatch");
        r.AddModVec(values.data(), values.data(), rhs.values.data());
        return *this;
    }

    RingElement& operator-=(const RingElement& rhs) {
        const Ring& r = ring();
        if (!SameRing(r, rhs.base_ring))
            throw std::invalid_argument("RingElement::operator-= ring mismatch");
        if (repr != rhs.repr)
            throw std::logic_error("RingElement::operator-= form mismatch");
        r.SubModVec(values.data(), values.data(), rhs.values.data());
        return *this;
    }

    RingElement& operator*=(const RingElement& rhs) {
        const Ring& r = ring();
        if (!SameRing(r, rhs.base_ring))
            throw std::invalid_argument("RingElement::operator*= ring mismatch");
        if (repr != Form::NTT || rhs.repr != Form::NTT)
            throw std::logic_error("RingElement::operator*= requires NTT form");
        r.MulModVec(values.data(), values.data(), rhs.values.data());
        return *this;
    }

    RingElement operator-() const {
        const Ring& r = ring();
        const std::uint64_t Q = r.modulus();
        RingElement out(r, repr);
        for (int j = 0; j < r.degree(); ++j)
            out.values[j] = NegMod(values[j], Q);
        return out;
    }

    friend RingElement operator+(RingElement lhs, const RingElement& rhs) {
        lhs += rhs;
        return lhs;
    }

    friend RingElement operator-(RingElement lhs, const RingElement& rhs) {
        lhs -= rhs;
        return lhs;
    }

    friend RingElement operator*(RingElement lhs, const RingElement& rhs) {
        lhs *= rhs;
        return lhs;
    }

    // Add coeff * X^exp mod (X^N + 1).
    void AddMonomial(std::int64_t exp, std::uint64_t coeff) {
        if (repr != Form::Coeff)
            throw std::logic_error("RingElement::AddMonomial requires Coeff form");
        const Ring& r = ring();
        const int N = r.degree();
        const std::uint64_t Q = r.modulus();
        const int two_n = 2 * N;
        int j = static_cast<int>(exp % two_n);
        if (j < 0) j += two_n;
        const int idx = j % N;
        const std::uint64_t term = (j < N) ? (coeff % Q) : NegMod(coeff % Q, Q);
        values[idx] = AddMod(values[idx], term, Q);
    }

    // Compute out = X^exp * (*this) mod (X^N + 1).
    void MulMonomial(RingElement& out, std::int64_t exp) const {
        if (repr != Form::Coeff)
            throw std::logic_error("RingElement::MulMonomial requires Coeff form");
        const Ring& r = ring();
        if (&out == this) {
            out = MulMonomial(exp);
            return;
        }
        const int N = r.degree();
        if (!SameRing(out.base_ring, r)) out.base_ring = r;
        out.repr = Form::Coeff;
        if (out.degree() != N) out.values.resize(N);

        const std::uint64_t Q = r.modulus();
        const int two_n = 2 * N;
        int j = static_cast<int>(exp % two_n);
        if (j < 0) j += two_n;
        if (j < N) {
            const int s = j;
            for (int u = 0; u < s; ++u) out.values[u] = NegMod(values[N - s + u], Q);
            for (int u = s; u < N; ++u) out.values[u] = values[u - s];
        } else {
            const int s = j - N;
            for (int u = 0; u < s; ++u) out.values[u] = values[N - s + u];
            for (int u = s; u < N; ++u) out.values[u] = NegMod(values[u - s], Q);
        }
    }

    RingElement MulMonomial(std::int64_t exp) const {
        RingElement out(ring(), Form::Coeff);
        MulMonomial(out, exp);
        return out;
    }

    // Compute out = (X^exp - 1) * (*this) mod (X^N + 1) in one pass.
    void MulMonomialDiff(RingElement& out, std::int64_t exp) const {
        if (repr != Form::Coeff)
            throw std::logic_error("RingElement::MulMonomialDiff requires Coeff form");
        const Ring& r = ring();
        if (&out == this) {
            out = MulMonomialDiff(exp);
            return;
        }
        const int N = r.degree();
        if (!SameRing(out.base_ring, r)) out.base_ring = r;
        out.repr = Form::Coeff;
        if (out.degree() != N) out.values.resize(N);

        const std::uint64_t Q = r.modulus();
        const int two_n = 2 * N;
        int j = static_cast<int>(exp % two_n);
        if (j < 0) j += two_n;
        if (j < N) {
            const int s = j;
            for (int u = 0; u < s; ++u) {
                out.values[u] = NegMod(AddMod(values[N - s + u], values[u], Q), Q);
            }
            for (int u = s; u < N; ++u) {
                out.values[u] = SubMod(values[u - s], values[u], Q);
            }
        } else {
            const int s = j - N;
            for (int u = 0; u < s; ++u) {
                out.values[u] = SubMod(values[N - s + u], values[u], Q);
            }
            for (int u = s; u < N; ++u) {
                out.values[u] = NegMod(AddMod(values[u - s], values[u], Q), Q);
            }
        }
    }

    RingElement MulMonomialDiff(std::int64_t exp) const {
        RingElement out(ring(), Form::Coeff);
        MulMonomialDiff(out, exp);
        return out;
    }

private:
    Ring base_ring;
    Form repr = Form::Coeff;
    std::vector<std::uint64_t> values;
};

} // namespace SubringFDFB
