#include "glwe.h"
#ifdef _OPENMP
#include <omp.h>
#endif

namespace SubringFDFB {
namespace {

void DecomposeToBuffer(const RingElement& poly, std::uint64_t* out_digits, int d, int logB) {
    if (!poly.is_coeff())
        throw std::logic_error("GadgetDecompose requires Coeff form");
    const int N = poly.degree();
    const std::uint64_t Q = poly.ring().modulus();
    const std::uint64_t half_Q = Q >> 1;
    const auto Q_i64 = static_cast<std::int64_t>(Q);
    const std::int64_t B = std::int64_t{1} << logB;
    const std::int64_t half_B = B >> 1;
    const std::int64_t mask = B - 1;
    const std::uint64_t* __restrict src = poly.data();
    std::uint64_t* __restrict dst = out_digits;

    for (int j = 0; j < N; ++j) {
        const std::uint64_t x = src[j];
        std::int64_t v = (x > half_Q) ? (static_cast<std::int64_t>(x) - Q_i64)
                                      : static_cast<std::int64_t>(x);
        for (int l = 0; l < d; ++l) {
            const std::int64_t r = ((v + half_B) & mask) - half_B;
            dst[l * N + j] = std::uint64_t(r < 0 ? r + Q_i64 : r);
            v = (v - r) >> logB;
        }
    }
}

GLWECiphertext EncryptGLWEZero(const Ring& ring, const GaussianSampler& sampler,
                               const std::vector<RingElement>& z_ntt, RandomGenerator& rng) {
    const int k = static_cast<int>(z_ntt.size());
    const int N = ring.degree();
    const std::uint64_t Q = ring.modulus();
    GLWECiphertext ct(ring, k, Form::Coeff);
    RingElement acc_ntt(ring, Form::NTT);

    for (int l = 0; l < k; ++l) {
        RingElement& mask = ct.a(l);
        for (int j = 0; j < N; ++j) mask[j] = rng.Uniform(Q);
        RingElement mask_ntt = mask;
        mask_ntt.ToNTT();
        acc_ntt += mask_ntt * z_ntt[l];
    }
    acc_ntt.ToCoeff();
    ct.b() = std::move(acc_ntt);
    for (int j = 0; j < N; ++j) {
        const int err = sampler.Sample(rng);
        if (err >= 0) {
            ct.b()[j] = AddMod(ct.b()[j], std::uint64_t(err) % Q, Q);
        } else {
            ct.b()[j] = SubMod(ct.b()[j], std::uint64_t(-std::int64_t(err)) % Q, Q);
        }
    }
    return ct;
}

GGSWCiphertext EncryptGGSWWithNTT(const Context& ctx, const std::vector<RingElement>& z_ntt,
                                  int m, RandomGenerator& rng) {
    const Ring& ring = ctx.ring(0);
    const GaussianSampler& sampler = ctx.glwe_sampler();
    const std::uint64_t Q = ring.modulus();
    const int k = ctx.k();
    const int d = ctx.d();
    GGSWCiphertext ct(ring, k, d);

    const std::uint64_t m_mod = (m >= 0) ? (std::uint64_t(m) % Q)
                                         : NegMod(std::uint64_t(-std::int64_t(m)) % Q, Q);
    for (int block = 0; block <= k; ++block) {
        for (int digit = 0; digit < d; ++digit) {
            GLWECiphertext& glwe = ct.row(block, digit);
            glwe = EncryptGLWEZero(ring, sampler, z_ntt, rng);
            const std::uint64_t B_pow = (std::uint64_t{1} << (digit * ctx.logB())) % Q;
            const auto gadget = std::uint64_t((__uint128_t(m_mod) * B_pow) % Q);
            glwe[block][0] = AddMod(glwe[block][0], gadget, Q);
        }
    }
    return ct;
}

} // namespace

GLWESecretKey::GLWESecretKey(int k, int N, std::vector<int> s)
    : dim(k), deg(N), values(std::move(s)) {
    if (k < 1 || N < 1 || (N & (N - 1)) != 0 || static_cast<int>(values.size()) != k * N)
        throw std::invalid_argument("invalid GLWE secret key dimensions");
}

GLWESecretKey::GLWESecretKey(const Context& context, std::vector<int> s, int level)
    : ctx(context), subring_level(level) {
    if (level < 0 || level > ctx.T())
        throw std::invalid_argument("GLWE secret key subring level out of range [0, T]");
    dim = ctx.k() << level;
    deg = ctx.N() >> level;
    values = std::move(s);
    if (static_cast<int>(values.size()) != dim * deg)
        throw std::invalid_argument("GLWE secret key size does not match Context level");
}

GLWESecretKey GLWESecretKey::Generate(const Context& context, RandomGenerator& rng) {
    std::vector<int> s(context.k() * context.N());
    for (auto& c : s) c = rng.SampleTernary();
    return GLWESecretKey(context, std::move(s), 0);
}

GLWESecretKey GLWESecretKey::Generate(int k, int N, RandomGenerator& rng) {
    if (k < 1 || N < 1 || (N & (N - 1)) != 0)
        throw std::invalid_argument("invalid GLWE secret key dimensions");
    std::vector<int> s(k * N);
    for (auto& c : s) c = rng.SampleTernary();
    return GLWESecretKey(k, N, std::move(s));
}

const Context& GLWESecretKey::context() const {
    if (!ctx) throw std::logic_error("GLWE secret key has no associated Context");
    return ctx;
}

GLWECiphertext GLWESecretKey::Encrypt(const RingElement& poly, RandomGenerator& rng) const {
    const Context& c = context();
    if (!poly.is_coeff())
        throw std::logic_error("GLWESecretKey::Encrypt requires Coeff-form plaintext");
    const Ring& ring = c.ring(subring_level);
    if (!SameRing(poly.ring(), ring))
        throw std::invalid_argument("GLWE plaintext ring does not match secret key");

    GLWECiphertext ct = EncryptGLWEZero(ring, c.glwe_sampler(), ToNTT(ring), rng);
    ct.b() += poly;
    return ct;
}

GLWECiphertext GLWESecretKey::Encrypt(const std::vector<int>& m, int t, RandomGenerator& rng) const {
    const Context& c = context();
    if (t < 2 || t > c.N())
        throw std::invalid_argument("plaintext modulus must lie in [2, N]");
    if (static_cast<int>(m.size()) != deg)
        throw std::invalid_argument("GLWE message length does not match ring degree");

    const Ring& ring = c.ring(subring_level);
    const std::uint64_t Q = ring.modulus();
    const std::uint64_t t_u64 = t;
    RingElement poly(ring, Form::Coeff);
    for (int j = 0; j < deg; ++j) {
        if (m[j] < 0 || m[j] >= t)
            throw std::invalid_argument("GLWE plaintext coefficient outside [0, t)");
        poly[j] = std::uint64_t((__uint128_t(m[j]) * Q + t_u64 / 2) / t_u64) % Q;
    }
    return Encrypt(poly, rng);
}

RingElement GLWESecretKey::Decrypt(const GLWECiphertext& ct) const {
    const Context& c = context();
    const Ring& ring = c.ring(subring_level);
    if (ct.k() != dim || !SameRing(ct.ring(), ring))
        throw std::invalid_argument("GLWE ciphertext dimensions or ring do not match secret key");
    if (!ct.HasForm(Form::Coeff))
        throw std::logic_error("GLWESecretKey::Decrypt requires Coeff-form ciphertext");

    const auto z_ntt = ToNTT(ring);
    RingElement acc_ntt(ring, Form::NTT);
    for (int l = 0; l < dim; ++l) {
        RingElement a_ntt = ct.a(l);
        a_ntt.ToNTT();
        acc_ntt += a_ntt * z_ntt[l];
    }
    acc_ntt.ToCoeff();
    return ct.b() - acc_ntt;
}

std::vector<int> GLWESecretKey::Decrypt(const GLWECiphertext& ct, int t) const {
    const Context& c = context();
    if (t < 2 || t > c.N())
        throw std::invalid_argument("plaintext modulus must lie in [2, N]");

    const std::uint64_t Q = c.Q();
    const std::uint64_t t_u64 = t;
    const RingElement phase = Decrypt(ct);
    std::vector<int> out(deg, 0);
    for (int j = 0; j < deg; ++j)
        out[j] = static_cast<int>(((__uint128_t(phase[j]) * t_u64 + Q / 2) / Q) % t_u64);
    return out;
}

LWESecretKey GLWESecretKey::ExtractLWEKey() const {
    return LWESecretKey(values);
}

GLWESecretKey GLWESecretKey::ExtractSubringKey(int rel_level) const {
    if (rel_level < 0 || rel_level >= 30 || (deg >> rel_level) < 1)
        throw std::invalid_argument("invalid subring extraction level");
    if (rel_level == 0)
        return *this;

    const int m = 1 << rel_level;
    const int sub_N = deg >> rel_level;
    const int sub_k = dim << rel_level;
    std::vector<int> sub_coeffs(sub_k * sub_N);
    for (int l = 0; l < dim; ++l) {
        for (int w = 0; w < m; ++w) {
            for (int u = 0; u < sub_N; ++u)
                sub_coeffs[(l * m + w) * sub_N + u] = values[l * deg + (m * u + w)];
        }
    }
    if (ctx)
        return GLWESecretKey(ctx, std::move(sub_coeffs), subring_level + rel_level);
    return GLWESecretKey(sub_k, sub_N, std::move(sub_coeffs));
}

std::vector<RingElement> GLWESecretKey::ToNTT(const Ring& ring) const {
    if (ring.degree() != deg)
        throw std::invalid_argument("ring degree does not match GLWE secret key");

    const std::uint64_t Q = ring.modulus();
    std::vector<RingElement> z_ntt(dim, RingElement(ring, Form::Coeff));
    for (int l = 0; l < dim; ++l) {
        for (int j = 0; j < deg; ++j) {
            const int v = values[l * deg + j];
            z_ntt[l][j] = (v >= 0) ? (std::uint64_t(v) % Q)
                                   : NegMod(std::uint64_t(-std::int64_t(v)) % Q, Q);
        }
        z_ntt[l].ToNTT();
    }
    return z_ntt;
}

const Ring& GLWECiphertext::ring() const {
    if (polys.empty()) throw std::logic_error("uninitialized GLWECiphertext");
    return polys[0].ring();
}

Form GLWECiphertext::form() const {
    if (polys.empty()) return Form::Coeff;
    const Form f = polys[0].form();
    for (const auto& p : polys) {
        if (p.form() != f)
            throw std::logic_error("inconsistent component forms in GLWECiphertext");
    }
    return f;
}

bool GLWECiphertext::HasForm(Form expected) const {
    if (polys.empty()) return false;
    for (const auto& p : polys) {
        if (p.form() != expected) return false;
    }
    return true;
}

void GLWECiphertext::ToNTT() {
    if (!HasForm(Form::Coeff))
        throw std::logic_error("GLWECiphertext::ToNTT requires Coeff form");
    for (auto& poly : polys) poly.ToNTT();
}

void GLWECiphertext::ToCoeff() {
    if (!HasForm(Form::NTT))
        throw std::logic_error("GLWECiphertext::ToCoeff requires NTT form");
    for (auto& poly : polys) poly.ToCoeff();
}

GLWECiphertext& GLWECiphertext::operator+=(const GLWECiphertext& rhs) {
    if (polys.empty() || polys.size() != rhs.polys.size())
        throw std::invalid_argument("GLWECiphertext::operator+= dimension mismatch");
    if (form() != rhs.form())
        throw std::logic_error("GLWECiphertext::operator+= form mismatch");
    for (std::size_t c = 0; c < polys.size(); ++c)
        polys[c] += rhs.polys[c];
    return *this;
}

GLWECiphertext& GLWECiphertext::operator-=(const GLWECiphertext& rhs) {
    if (polys.empty() || polys.size() != rhs.polys.size())
        throw std::invalid_argument("GLWECiphertext::operator-= dimension mismatch");
    if (form() != rhs.form())
        throw std::logic_error("GLWECiphertext::operator-= form mismatch");
    for (std::size_t c = 0; c < polys.size(); ++c)
        polys[c] -= rhs.polys[c];
    return *this;
}

GLWECiphertext& GLWECiphertext::operator*=(const RingElement& plain) {
    if (polys.empty() || !SameRing(ring(), plain.ring()))
        throw std::invalid_argument("GLWECiphertext::operator*= ring mismatch");
    if (!HasForm(Form::NTT) || !plain.is_ntt())
        throw std::logic_error("GLWECiphertext::operator*= requires NTT form");

    bool aliases = false;
    for (const auto& poly : polys) {
        if (&poly == &plain) {
            aliases = true;
            break;
        }
    }
    if (aliases) {
        const RingElement factor = plain;
        for (auto& poly : polys)
            poly *= factor;
        return *this;
    }

    for (auto& poly : polys)
        poly *= plain;
    return *this;
}

GLWECiphertext GLWECiphertext::operator-() const {
    if (polys.empty())
        throw std::logic_error("uninitialized GLWECiphertext");
    GLWECiphertext out = *this;
    for (auto& poly : out.polys)
        poly = -poly;
    return out;
}

LWECiphertext GLWECiphertext::SampleExtract(int pos, int stride) const {
    if (!HasForm(Form::Coeff))
        throw std::logic_error("GLWECiphertext::SampleExtract requires Coeff form");
    const int deg = N();
    const int dim = k();
    const std::uint64_t Q = ring().modulus();
    const bool pow2_stride = stride >= 1 && (stride & (stride - 1)) == 0;
    if (dim < 1 || deg < 1 || pos < 0 || pos >= deg || !pow2_stride || (dim % stride) != 0)
        throw std::invalid_argument("invalid SampleExtract arguments");

    LWECiphertext out(dim * deg, Q, b()[pos] % Q);
    for (int l = 0; l < dim; ++l) {
        const RingElement& mask = a(l);
        const int base = (l / stride) * (deg * stride) + (l % stride);
        for (int u = 0; u <= pos; ++u)
            out.a(base + stride * u) = mask[pos - u] % Q;
        for (int u = pos + 1; u < deg; ++u)
            out.a(base + stride * u) = NegMod(mask[deg + pos - u] % Q, Q);
    }
    return out;
}

GLWECiphertext GLWECiphertext::GenSampleExtract(const Context& ctx, int level, int pos) const {
    if (!HasForm(Form::Coeff))
        throw std::logic_error("GLWECiphertext::GenSampleExtract requires Coeff form");
    if (level < 0 || level > ctx.T() || k() != ctx.k() || !SameRing(ring(), ctx.ring(0)))
        throw std::invalid_argument("GenSampleExtract ciphertext or level mismatch");

    const int m = 1 << level;
    if (pos < 0 || pos >= m)
        throw std::invalid_argument("GenSampleExtract slot position out of range [0, 2^level)");
    if (level == 0)
        return *this;

    const Ring& subring = ctx.ring(level);
    const int N_i = subring.degree();
    const std::uint64_t Q = subring.modulus();
    GLWECiphertext out(subring, ctx.k() << level, Form::Coeff);
    for (int u = 0; u < N_i; ++u)
        out.b()[u] = b()[m * u + pos];

    for (int l = 0; l < k(); ++l) {
        const RingElement& src = a(l);
        for (int w = 0; w < m; ++w) {
            RingElement& dst = out.a(l * m + w);
            const int diff = pos - w;
            for (int u = 0; u < N_i; ++u) {
                const int idx = m * u + diff;
                dst[u] = (idx < 0) ? NegMod(src[ctx.N() + idx], Q) : src[idx];
            }
        }
    }
    return out;
}

GGSWCiphertext GGSWCiphertext::Encrypt(const Context& ctx, const GLWESecretKey& sk,
                                       int m, RandomGenerator& rng) {
    if (sk.k() != ctx.k() || sk.N() != ctx.N())
        throw std::invalid_argument("GLWE secret key dimensions do not match Context");
    return EncryptGGSWWithNTT(ctx, sk.ToNTT(ctx.ring(0)), m, rng);
}

ExtendedGGSWCiphertext GGSWCiphertext::GenSampleExtract(const Context& ctx, int level) const {
    if (level < 0 || level > ctx.T() || dim != ctx.k() || digits != ctx.d() || N() != ctx.N())
        throw std::invalid_argument("GGSWCiphertext::GenSampleExtract dimensions mismatch");
    for (const auto& glwe : rows) {
        if (!glwe.HasForm(Form::Coeff) || !SameRing(glwe.ring(), ctx.ring(0))) {
            throw std::logic_error(
                "GGSWCiphertext::GenSampleExtract requires Coeff-form full-ring rows");
        }
    }

    const Ring& subring = ctx.ring(level);
    const int N_i = subring.degree();
    const std::uint64_t Q = subring.modulus();
    const int m = ctx.N() / N_i;
    const int k = ctx.k();
    const int d = ctx.d();
    const int full_rows = (k + 1) * d;
    const int span = 2 * m - 1;
    const int k_i = k * m;
    const int ext_cols = k_i + 1;
    const int ext_rows = ext_cols * d;

    ExtendedGGSWCiphertext out(subring, ext_rows, ext_cols, ctx.logB());
    const std::size_t max_polys = std::size_t(d) * (1 + 2 * k_i + k * k * span);
    out.storage.resize(max_polys * N_i);

    // The slice at (j, w) depends only on j - w, so compute and NTT each distinct slice once.
    std::vector<std::int64_t> cache(full_rows * (k + 1) * span, -1);
    std::uint32_t next_off = 0;

    auto extract_slice = [&](int r, int comp, int diff) -> std::uint32_t {
        const int key = (r * (k + 1) + comp) * span + (diff + m - 1);
        if (cache[key] < 0) {
            const RingElement& src = row(r)[comp];
            std::uint64_t* dst = out.storage.data() + next_off;
            for (int u = 0; u < N_i; ++u) {
                const int idx = m * u + diff;
                dst[u] = (idx < 0) ? NegMod(src[m * N_i + idx], Q) : src[idx];
            }
            subring.ForwardNTT(dst);
            cache[key] = next_off;
            next_off += static_cast<std::uint32_t>(N_i);
        }
        return static_cast<std::uint32_t>(cache[key]);
    };

    int out_r = 0;
    for (int block = 0; block <= k; ++block) {
        const int count = (block == 0) ? 1 : m;
        for (int j = 0; j < count; ++j) {
            for (int digit = 0; digit < d; ++digit) {
                const int r = block * d + digit;
                std::uint32_t* offs = out.offsets.data() + out_r * ext_cols;
                int col = 0;
                offs[col++] = extract_slice(r, 0, j);
                for (int l = 1; l <= k; ++l) {
                    for (int w = 0; w < m; ++w)
                        offs[col++] = extract_slice(r, l, j - w);
                }
                ++out_r;
            }
        }
    }
    return out;
}

BlindRotationKey BlindRotationKey::Extend(const Context& ctx,
                                          const std::vector<GGSWCiphertext>& full_brk) {
    if (static_cast<int>(full_brk.size()) != ctx.n())
        throw std::invalid_argument("full-ring BRK size does not match LWE dimension n");
    for (const auto& ct : full_brk) {
        if (ct.k() != ctx.k() || ct.d() != ctx.d() || ct.N() != ctx.N())
            throw std::invalid_argument("full-ring GGSW dimensions mismatch");
        for (int r = 0; r < ct.num_rows(); ++r) {
            if (!ct.row(r).HasForm(Form::Coeff) || !SameRing(ct.row(r).ring(), ctx.ring(0))) {
                throw std::logic_error(
                    "BlindRotationKey::Extend requires Coeff-form full-ring rows");
            }
        }
    }

    BlindRotationKey out;
    out.keys.assign(ctx.T() + 1, std::vector<ExtendedGGSWCiphertext>(ctx.n()));

#ifdef _OPENMP
    const int threads = std::max(1, std::min(omp_get_max_threads(), ctx.n()));
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int p = 0; p < ctx.n(); ++p) {
        for (int i = 0; i <= ctx.T(); ++i)
            out.keys[i][p] = full_brk[p].GenSampleExtract(ctx, i);
    }
    return out;
}

BlindRotationKey BlindRotationKey::Generate(const Context& ctx, const LWESecretKey& lwe_sk,
                                            const GLWESecretKey& glwe_sk, RandomGenerator& rng) {
    if (lwe_sk.n() != ctx.n())
        throw std::invalid_argument("wrong LWE secret key dimension");
    for (int s : lwe_sk.coeffs()) {
        if (s != 0 && s != 1)
            throw std::invalid_argument("BlindRotationKey requires a binary LWE secret key");
    }
    if (glwe_sk.k() != ctx.k() || glwe_sk.N() != ctx.N())
        throw std::invalid_argument("wrong GLWE secret key dimensions");

    const auto z_ntt = glwe_sk.ToNTT(ctx.ring(0));

    BlindRotationKey out;
    out.keys.assign(ctx.T() + 1, std::vector<ExtendedGGSWCiphertext>(ctx.n()));

    // Process full-ring GGSW keys in small batches to reduce peak memory.
    constexpr int BATCH = 32;
    std::vector<GGSWCiphertext> batch(std::min(BATCH, ctx.n()));

    for (int base = 0; base < ctx.n(); base += BATCH) {
        const int len = std::min(BATCH, ctx.n() - base);
        for (int b = 0; b < len; ++b)
            batch[b] = EncryptGGSWWithNTT(ctx, z_ntt, lwe_sk[base + b], rng);
#ifdef _OPENMP
        const int threads = std::max(1, std::min(omp_get_max_threads(), len));
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
        for (int b = 0; b < len; ++b) {
            for (int i = 0; i <= ctx.T(); ++i)
                out.keys[i][base + b] = batch[b].GenSampleExtract(ctx, i);
        }
    }
    return out;
}

// Homomorphically rotate tv by step * phase(ct) in the subring at the given level.
GLWECiphertext BlindRotationKey::BlindRotate(const Context& ctx, const LWECiphertext& ct,
                                             const RingElement& tv, int level, int step) const {
    if (n() != ctx.n() || T() != ctx.T() || ct.n() != ctx.n() || ct.q() != std::uint64_t(ctx.q()))
        throw std::invalid_argument("BlindRotate dimension or modulus mismatch");
    if (level < 0 || level > T())
        throw std::invalid_argument("BlindRotate subring level out of range [0, T]");
    if (!tv.is_coeff())
        throw std::logic_error("BlindRotate test vector must be in Coeff form");

    const Ring& ring = ctx.ring(level);
    if (!SameRing(tv.ring(), ring))
        throw std::invalid_argument("BlindRotate test vector ring does not match subring");

    const int q = ctx.q();
    const int k_i = ctx.k() << level;
    const int N_i = ring.degree();
    const int cols = k_i + 1;
    const int rows = cols * ctx.d();
    for (int p = 0; p < ctx.n(); ++p) {
        const ExtendedGGSWCiphertext& k_p = key(level, p);
        if (!SameRing(k_p.ring(), ring) || k_p.cols() != cols ||
            k_p.rows() != rows || k_p.logB() != ctx.logB()) {
            throw std::invalid_argument("BlindRotate key parameters do not match Context");
        }
    }

    GLWECiphertext acc(ring, k_i, Form::Coeff);
    tv.MulMonomial(acc.b(), std::int64_t(step) * std::int64_t(ct.b() % std::uint64_t(q)));

    GLWECiphertext diff(ring, k_i, Form::Coeff);
    GLWECiphertext prod(ring, k_i, Form::Coeff);
    const std::int64_t two_n = 2 * N_i;
    for (int p = 0; p < ctx.n(); ++p) {
        const std::int64_t exp = -std::int64_t(step) * std::int64_t(ct.a(p) % std::uint64_t(q));
        if ((exp % two_n) == 0) continue;
        for (int c = 0; c <= k_i; ++c)
            acc[c].MulMonomialDiff(diff[c], exp);
        ExternalProduct(prod, key(level, p), diff);
        for (int c = 0; c <= k_i; ++c)
            acc[c] += prod[c];
    }
    return acc;
}

std::size_t BlindRotationKey::ByteSize() const {
    std::size_t total = 0;
    for (const auto& level : keys) {
        for (const auto& ct : level)
            total += ct.ByteSize();
    }
    return total;
}

std::vector<RingElement> GadgetDecompose(const RingElement& poly, int d, int logB) {
    if (!poly.is_coeff())
        throw std::logic_error("GadgetDecompose requires Coeff form");
    const Ring& ring = poly.ring();
    if (d < 1 || logB < 2 || logB > ring.modulus_bits())
        throw std::invalid_argument("invalid GadgetDecompose arguments");

    const int N = poly.degree();
    std::vector<RingElement> out_digits;
    out_digits.reserve(d);
    std::vector<std::uint64_t> flat(std::size_t(d) * N);
    DecomposeToBuffer(poly, flat.data(), d, logB);

    for (int l = 0; l < d; ++l) {
        const auto begin = flat.begin() + std::ptrdiff_t(l) * N;
        const auto end = flat.begin() + std::ptrdiff_t(l + 1) * N;
        out_digits.emplace_back(ring, std::vector<std::uint64_t>(begin, end), Form::Coeff);
    }
    return out_digits;
}

void ExternalProduct(GLWECiphertext& out, const ExtendedGGSWCiphertext& ggsw,
                     const GLWECiphertext& glwe) {
    const Ring& ring = ggsw.ring();
    const int N = ring.degree();
    const int cols = ggsw.cols();
    const int rows = ggsw.rows();
    const int logB = ggsw.logB();
    if (cols < 2 || rows <= 0 || (rows % cols) != 0 ||
        glwe.size() != cols || !SameRing(glwe.ring(), ring)) {
        throw std::invalid_argument("ExternalProduct dimension or ring mismatch");
    }
    if (!glwe.HasForm(Form::Coeff) || ggsw.form() != Form::NTT)
        throw std::logic_error("ExternalProduct requires Coeff GLWE and NTT GGSW");
    if (logB < 2 || logB > ring.modulus_bits())
        throw std::invalid_argument("ExternalProduct invalid gadget logB");

    const int d = rows / cols;

    thread_local intel::hexl::AlignedVector64<std::uint64_t> decomp;
    thread_local std::vector<std::uint64_t> tmp;
    const std::size_t need = std::size_t(rows) * N;
    if (decomp.size() < need) decomp.resize(need);
    if (tmp.size() < std::size_t(N)) tmp.resize(N);

    for (int c = 0; c < cols; ++c) {
        std::uint64_t* c_digits = decomp.data() + std::size_t(c * d) * N;
        DecomposeToBuffer(glwe[c], c_digits, d, logB);
        for (int l = 0; l < d; ++l)
            ring.ForwardNTT(c_digits + std::size_t(l) * N);
    }

    if (out.size() != cols || !SameRing(out.ring(), ring)) {
        out = GLWECiphertext(ring, cols - 1, Form::NTT);
    } else {
        for (int c = 0; c < cols; ++c)
            out[c].SetForm(Form::NTT);
    }

    const int q_bits = ring.modulus_bits();
    const bool can_lazy = (q_bits < 63) &&
                          (std::uint64_t(rows) <= (std::uint64_t{1} << (63 - q_bits)));
#if defined(__AVX512F__)
    const bool use_lazy = can_lazy && (rows >= 8);
#else
    const bool use_lazy = can_lazy;
#endif

    // Sum products in 128-bit integers and reduce mod Q once per coefficient.
    // Process 64 coefficients per tile so the accumulators stay in L1 cache.
    if (use_lazy) {
        constexpr int TILE = 64;
        for (int c = 0; c < cols; ++c) {
            std::uint64_t* dst = out[c].data();
            for (int base = 0; base < N; base += TILE) {
                const int len = std::min(TILE, N - base);
                __uint128_t sum[TILE] = {};
                for (int r = 0; r < rows; ++r) {
                    const std::uint64_t* g_ptr = decomp.data() + std::size_t(r) * N + base;
                    const std::uint64_t* k_ptr = ggsw.poly(r, c) + base;
                    for (int u = 0; u < len; ++u)
                        sum[u] += __uint128_t(g_ptr[u]) * k_ptr[u];
                }
                for (int u = 0; u < len; ++u)
                    dst[base + u] = ring.BarrettReduce(sum[u]);
            }
        }
    } else {
        for (int c = 0; c < cols; ++c) {
            ring.MulModVec(out[c].data(), decomp.data(), ggsw.poly(0, c));
            for (int r = 1; r < rows; ++r) {
                ring.MulModVec(tmp.data(), decomp.data() + std::size_t(r) * N, ggsw.poly(r, c));
                ring.AddModVec(out[c].data(), out[c].data(), tmp.data());
            }
        }
    }

    out.ToCoeff();
}

GLWECiphertext ExternalProduct(const ExtendedGGSWCiphertext& ggsw, const GLWECiphertext& glwe) {
    GLWECiphertext out;
    ExternalProduct(out, ggsw, glwe);
    return out;
}

} // namespace SubringFDFB
