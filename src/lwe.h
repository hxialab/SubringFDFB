#pragma once

#include "context.h"

namespace SubringFDFB {

class LWECiphertext {
public:
    LWECiphertext() = default;

    LWECiphertext(int n, std::uint64_t q, std::uint64_t b = 0)
        : mod(q), body(q >= 2 ? (b % q) : b), mask(n, 0) {
        if (n < 0 || q < 2)
            throw std::invalid_argument("invalid LWECiphertext dimensions or modulus");
    }

    LWECiphertext(std::uint64_t q, std::uint64_t b, std::vector<std::uint64_t> a)
        : mod(q), body(b), mask(std::move(a)) {
        if (q < 2)
            throw std::invalid_argument("LWECiphertext modulus must be >= 2");
        body %= q;
        for (auto& x : mask) x %= q;
    }

    int n() const { return static_cast<int>(mask.size()); }
    std::uint64_t q() const { return mod; }

    std::uint64_t b() const { return body; }
    std::uint64_t& b() { return body; }

    std::uint64_t a(int i) const { return mask[i]; }
    std::uint64_t& a(int i) { return mask[i]; }

    const std::vector<std::uint64_t>& a() const { return mask; }
    std::vector<std::uint64_t>& a() { return mask; }

    LWECiphertext& operator+=(const LWECiphertext& rhs);
    LWECiphertext& operator-=(const LWECiphertext& rhs);
    LWECiphertext& operator+=(std::uint64_t delta);
    LWECiphertext& operator-=(std::uint64_t delta);
    LWECiphertext& operator*=(std::int64_t scalar);
    LWECiphertext operator-() const;

    friend LWECiphertext operator+(LWECiphertext lhs, const LWECiphertext& rhs) {
        lhs += rhs;
        return lhs;
    }

    friend LWECiphertext operator-(LWECiphertext lhs, const LWECiphertext& rhs) {
        lhs -= rhs;
        return lhs;
    }

    friend LWECiphertext operator+(LWECiphertext ct, std::uint64_t delta) {
        ct += delta;
        return ct;
    }

    friend LWECiphertext operator+(std::uint64_t delta, LWECiphertext ct) {
        ct += delta;
        return ct;
    }

    friend LWECiphertext operator-(LWECiphertext ct, std::uint64_t delta) {
        ct -= delta;
        return ct;
    }

    friend LWECiphertext operator*(LWECiphertext ct, std::int64_t scalar) {
        ct *= scalar;
        return ct;
    }

    friend LWECiphertext operator*(std::int64_t scalar, LWECiphertext ct) {
        ct *= scalar;
        return ct;
    }

    void ModSwitch(std::uint64_t to_q);

private:
    std::uint64_t mod = 0;
    std::uint64_t body = 0;
    std::vector<std::uint64_t> mask;
};

class LWESecretKey {
public:
    LWESecretKey() = default;
    explicit LWESecretKey(std::vector<int> s) : values(std::move(s)) {}
    LWESecretKey(const Context& context, std::vector<int> s);

    static LWESecretKey Generate(const Context& context, RandomGenerator& rng);

    LWECiphertext Encrypt(int m, int t, RandomGenerator& rng) const;
    int Decrypt(const LWECiphertext& ct, int t) const;

    int n() const { return static_cast<int>(values.size()); }
    int operator[](int i) const { return values[i]; }
    const std::vector<int>& coeffs() const { return values; }
    const Context& context() const;

private:
    Context ctx;
    std::vector<int> values;
};

class LWEKeySwitchKey {
public:
    LWEKeySwitchKey() = default;
    LWEKeySwitchKey(const Context& ctx, const LWESecretKey& src_sk,
                    const LWESecretKey& dst_sk, RandomGenerator& rng);

    int n() const { return dst_dim; }
    int src_n() const { return src_dim; }
    int logQ_ks() const { return ks_logQ; }
    int logB_ks() const { return ks_logB; }

    LWECiphertext KeySwitch(const LWECiphertext& ct) const;
    std::size_t ByteSize() const;

private:
    int dst_dim = 0;
    int src_dim = 0;
    int ks_logQ = 0;
    int ks_logB = 0;
    std::vector<std::vector<std::uint32_t>> tables;
};

} // namespace SubringFDFB
