#include "lwe.h"

namespace SubringFDFB {
namespace {

template <class IntT>
std::uint64_t SampleLWE(IntT* a_out, const LWESecretKey& sk, std::uint64_t phase,
                        std::uint64_t q, const GaussianSampler& sampler, RandomGenerator& rng) {
    const std::uint64_t mod_mask = q - 1;
    std::uint64_t b = phase + std::uint64_t(sampler.Sample(rng));
    const int n = sk.n();
    rng.GenerateBytes(a_out, std::size_t(n) * sizeof(IntT));
    const int* s = sk.coeffs().data();
    for (int i = 0; i < n; ++i) {
        const std::uint64_t ai = std::uint64_t(a_out[i]) & mod_mask;
        a_out[i] = static_cast<IntT>(ai);
        b += ai * std::uint64_t(s[i]);
    }
    return b & mod_mask;
}

} // namespace

LWECiphertext& LWECiphertext::operator+=(const LWECiphertext& rhs) {
    if (mod < 2 || mod != rhs.mod || rhs.n() != n())
        throw std::invalid_argument("LWECiphertext::operator+= dimension or modulus mismatch");
    body = AddMod(body % mod, rhs.body % mod, mod);
    for (std::size_t i = 0; i < mask.size(); ++i)
        mask[i] = AddMod(mask[i] % mod, rhs.mask[i] % mod, mod);
    return *this;
}

LWECiphertext& LWECiphertext::operator-=(const LWECiphertext& rhs) {
    if (mod < 2 || mod != rhs.mod || rhs.n() != n())
        throw std::invalid_argument("LWECiphertext::operator-= dimension or modulus mismatch");
    body = SubMod(body % mod, rhs.body % mod, mod);
    for (std::size_t i = 0; i < mask.size(); ++i)
        mask[i] = SubMod(mask[i] % mod, rhs.mask[i] % mod, mod);
    return *this;
}

LWECiphertext& LWECiphertext::operator+=(std::uint64_t delta) {
    if (mod < 2)
        throw std::logic_error("uninitialized LWECiphertext modulus");
    body = AddMod(body % mod, delta % mod, mod);
    return *this;
}

LWECiphertext& LWECiphertext::operator-=(std::uint64_t delta) {
    if (mod < 2)
        throw std::logic_error("uninitialized LWECiphertext modulus");
    body = SubMod(body % mod, delta % mod, mod);
    return *this;
}

LWECiphertext& LWECiphertext::operator*=(std::int64_t scalar) {
    if (mod < 2)
        throw std::logic_error("uninitialized LWECiphertext modulus");
    const std::uint64_t abs_s = (scalar >= 0)
        ? (std::uint64_t(scalar) % mod)
        : NegMod((std::uint64_t(-(scalar + 1)) + 1) % mod, mod);
    auto mul = [&](std::uint64_t x) -> std::uint64_t {
        return std::uint64_t((__uint128_t(x % mod) * abs_s) % mod);
    };
    body = mul(body);
    for (auto& x : mask) x = mul(x);
    return *this;
}

LWECiphertext LWECiphertext::operator-() const {
    if (mod < 2)
        throw std::logic_error("uninitialized LWECiphertext modulus");
    LWECiphertext out(n(), mod, NegMod(body % mod, mod));
    for (std::size_t i = 0; i < mask.size(); ++i)
        out.mask[i] = NegMod(mask[i] % mod, mod);
    return out;
}

void LWECiphertext::ModSwitch(std::uint64_t to_q) {
    if (mod < 2 || to_q < 2)
        throw std::invalid_argument("ModSwitch moduli must be >= 2");
    const std::uint64_t from_q = mod;
    auto scale = [=](std::uint64_t x) -> std::uint64_t {
        return std::uint64_t(((__uint128_t(x % from_q) * to_q + from_q / 2) / from_q) % to_q);
    };
    body = scale(body);
    for (auto& x : mask) x = scale(x);
    mod = to_q;
}

LWESecretKey::LWESecretKey(const Context& context, std::vector<int> s)
    : ctx(context), values(std::move(s)) {
    if (static_cast<int>(values.size()) != ctx.n())
        throw std::invalid_argument("LWE secret key dimension does not match Context");
}

LWESecretKey LWESecretKey::Generate(const Context& context, RandomGenerator& rng) {
    std::vector<int> s(context.n(), 0);
    std::fill_n(s.begin(), context.weight(), 1);
    rng.Shuffle(s.begin(), s.end());
    return LWESecretKey(context, std::move(s));
}

const Context& LWESecretKey::context() const {
    if (!ctx) throw std::logic_error("LWE secret key has no associated Context");
    return ctx;
}

LWECiphertext LWESecretKey::Encrypt(int m, int t, RandomGenerator& rng) const {
    const Context& c = context();
    if (t < 2 || t > c.N())
        throw std::invalid_argument("plaintext modulus must lie in [2, N]");
    if (m < 0 || m >= t)
        throw std::invalid_argument("plaintext message outside [0, t)");

    const std::uint64_t q_u64 = c.q();
    const std::uint64_t t_u64 = t;
    const auto phase = std::uint64_t((__uint128_t(m) * q_u64 + t_u64 / 2) / t_u64) % q_u64;
    LWECiphertext ct(n(), q_u64);
    ct.b() = SampleLWE(ct.a().data(), *this, phase, q_u64, c.lwe_sampler(), rng);
    return ct;
}

int LWESecretKey::Decrypt(const LWECiphertext& ct, int t) const {
    if (ct.n() != n())
        throw std::invalid_argument("LWE ciphertext dimension does not match secret key");
    const std::uint64_t q = ct.q();
    if (q < 2)
        throw std::invalid_argument("LWE ciphertext has invalid modulus");
    if (ctx) {
        if (q != std::uint64_t(ctx.q()))
            throw std::invalid_argument("LWE ciphertext modulus does not match Context");
        if (t < 2 || t > ctx.N())
            throw std::invalid_argument("plaintext modulus must lie in [2, N]");
    } else if (t < 2 || std::uint64_t(t) > q) {
        throw std::invalid_argument("plaintext modulus must lie in [2, q]");
    }

    const std::uint64_t t_u64 = t;
    if ((q & (q - 1)) == 0) {
        std::uint64_t phase = ct.b();
        for (int i = 0; i < n(); ++i)
            phase -= ct.a(i) * std::uint64_t(values[i]);
        phase &= (q - 1);
        return static_cast<int>(((__uint128_t(phase) * t_u64 + q / 2) / q) % t_u64);
    }

    std::uint64_t phase = ct.b() % q;
    for (int i = 0; i < n(); ++i) {
        const int s = values[i];
        if (s > 0) {
            const auto term = std::uint64_t((__uint128_t(ct.a(i) % q) * std::uint64_t(s)) % q);
            phase = SubMod(phase, term, q);
        } else if (s < 0) {
            const auto abs_s = std::uint64_t(-std::int64_t(s));
            const auto term = std::uint64_t((__uint128_t(ct.a(i) % q) * abs_s) % q);
            phase = AddMod(phase, term, q);
        }
    }
    return static_cast<int>(((__uint128_t(phase) * t_u64 + q / 2) / q) % t_u64);
}

LWEKeySwitchKey::LWEKeySwitchKey(const Context& ctx, const LWESecretKey& src_sk,
                                 const LWESecretKey& dst_sk, RandomGenerator& rng)
    : dst_dim(ctx.n()),
      src_dim(ctx.k() * ctx.N()),
      ks_logQ(ctx.logQ_ks()),
      ks_logB(ctx.logB_ks()) {
    if (dst_sk.n() != dst_dim || src_sk.n() != src_dim)
        throw std::invalid_argument("wrong LWE key-switching dimensions");

    const GaussianSampler& sampler = ctx.ks_sampler();
    const std::size_t stride = dst_dim + 1;
    const std::uint64_t q_ks = ctx.Q_ks();

    // Store encryptions of u * B_ks^j * s_i for all u in [1, B_ks) to avoid multiplications in KeySwitch.
    for (int shift = 0; shift < ks_logQ; shift += ks_logB) {
        const int radix = 1 << std::min(ks_logB, ks_logQ - shift);
        const std::size_t non_zero = radix - 1;
        auto& table = tables.emplace_back(std::size_t(src_dim) * non_zero * stride);
        auto* row = table.data();
        for (int s_i : src_sk.coeffs()) {
            for (int u = 1; u < radix; ++u) {
                const std::uint64_t m = (std::uint64_t(u) << shift) * std::uint64_t(s_i);
                row[0] = static_cast<std::uint32_t>(SampleLWE(row + 1, dst_sk, m, q_ks, sampler, rng));
                row += stride;
            }
        }
    }
}

LWECiphertext LWEKeySwitchKey::KeySwitch(const LWECiphertext& ct) const {
    if (tables.empty())
        throw std::logic_error("uninitialized LWEKeySwitchKey");
    const std::uint64_t q_ks = std::uint64_t{1} << ks_logQ;
    if (ct.n() != src_dim || ct.q() != q_ks)
        throw std::invalid_argument("wrong input LWE dimension or modulus for key switching");

    const auto mod_mask = static_cast<std::uint32_t>(q_ks - 1);
    const std::size_t stride = dst_dim + 1;
    std::uint32_t out_b = static_cast<std::uint32_t>(ct.b()) & mod_mask;
    std::vector<std::uint32_t> out_a(dst_dim, 0);

    int shift = 0;
    const auto& in_a = ct.a();
    for (const auto& table : tables) {
        const int radix = 1 << std::min(ks_logB, ks_logQ - shift);
        const std::size_t non_zero = radix - 1;
        for (std::size_t i = 0; i < in_a.size(); ++i) {
            const std::uint64_t digit = (in_a[i] >> shift) & std::uint64_t(radix - 1);
            if (digit == 0) continue;
            const auto* row = table.data() + (i * non_zero + (digit - 1)) * stride;
            out_b -= row[0];
            const auto* row_a = row + 1;
            for (int j = 0; j < dst_dim; ++j) out_a[j] -= row_a[j];
        }
        shift += ks_logB;
    }

    LWECiphertext out(dst_dim, q_ks, std::uint64_t(out_b & mod_mask));
    for (int j = 0; j < dst_dim; ++j)
        out.a(j) = std::uint64_t(out_a[j] & mod_mask);
    return out;
}

std::size_t LWEKeySwitchKey::ByteSize() const {
    std::size_t total = 0;
    for (const auto& table : tables)
        total += table.size() * sizeof(std::uint32_t);
    return total;
}

} // namespace SubringFDFB
