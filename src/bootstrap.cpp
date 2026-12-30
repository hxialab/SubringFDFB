#include "bootstrap.h"
#include <cstdlib>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace SubringFDFB {
namespace {

// Divide x in [0, Q) by 2^shift in Z_Q using the modular inverse of 2 for odd Q.
std::uint64_t DivPow2Mod(std::uint64_t x, int shift, std::uint64_t Q) {
    const std::uint64_t inv2 = (Q + 1) >> 1;
    x %= Q;
    for (int s = 0; s < shift; ++s)
        x = (x & 1) ? ((x >> 1) + inv2) : (x >> 1);
    return x;
}

// Estimate output LWE noise stddev for a kappa-rotation evaluation.
double NoiseStddev(const Context& ctx, Mode mode, int t, int h, int kappa) {
    const double q = static_cast<double>(ctx.q());
    const double Q = static_cast<double>(ctx.Q());
    const double Q_ks = static_cast<double>(ctx.Q_ks());
    const double B = std::ldexp(1.0, ctx.logB());
    const double B_ks = std::ldexp(1.0, ctx.logB_ks());
    const int d = ctx.d();
    const int d_ks = ctx.d_ks();
    const double sig_lwe2 = ctx.sigma_lwe() * ctx.sigma_lwe();
    const double sig_glwe2 = ctx.sigma_glwe() * ctx.sigma_glwe();
    const double sig_ks2 = ctx.sigma_ks() * ctx.sigma_ks();
    const double lut_norm2 = static_cast<double>(t) * h * h / ((ctx.q() % t == 0) ? 12.0 : 6.0);

    double v_eval = 0.0;
    for (int i = 0; i < kappa; ++i) {
        const int level = std::min(i, ctx.T());
        const double k_i = static_cast<double>(ctx.k() << level);
        const double N_i = static_cast<double>(ctx.N() >> level);
        const double v_br = static_cast<double>(ctx.n()) * (k_i + 1.0) * d * N_i *
                            (B * B / 12.0) * sig_glwe2;
        v_eval += (mode == Mode::SV) ? v_br : (lut_norm2 * v_br);
    }

    const double kN = static_cast<double>(ctx.k()) * ctx.N();
    const double v_ms1 = ((2.0 / 3.0) * kN + 1.0) / 12.0;
    const double v_ks = ((B_ks - 1.0) / B_ks) * kN * d_ks * sig_ks2;
    const double v_ms2 = (static_cast<double>(ctx.weight()) + 1.0) / 12.0;
    const double q_over_Q = q / Q;
    const double q_over_Qks = q / Q_ks;
    const double v_out = q_over_Q * q_over_Q * v_eval +
                         q_over_Qks * q_over_Qks * (v_ms1 + v_ks) + v_ms2;
    return std::sqrt(std::max(sig_lwe2, v_out));
}

// When t does not divide q, unaligned rounding intervals require all log2(q) blind rotations.
// Choosing interior endpoints gamma[v] as multiples of L = q / 2^kappa reduces this to at most kappa rotations.
// Search for an offset theta and endpoints gamma[v] that leave the widest margin around each shifted message center.
int AlignIntervals(int q, int t, int kappa, int& theta, std::vector<int>& gamma) {
    if ((std::int64_t{1} << kappa) < t) return -1;
    const int L = q >> kappa;
    const int mid_theta = (q / 2) / t;
    if ((q % t) == 0 && ((q / t) % L) == 0) {
        theta = mid_theta;
        gamma.resize(t + 1);
        for (int v = 0; v <= t; ++v) gamma[v] = v * (q / t);
        return std::min(mid_theta, (q / t) - 1 - mid_theta);
    }

    std::vector<int> centers(t);
    for (int mu = 0; mu < t; ++mu) {
        const auto num = std::uint64_t(mu) * std::uint64_t(q) + std::uint64_t(t / 2);
        centers[mu] = static_cast<int>(num / std::uint64_t(t));
    }

    const int max_theta = q - 1 - centers[t - 1];
    int best_rad = -1;
    std::int64_t best_sum = -1;
    int best_theta = 0;
    std::vector<int> cand(t + 1, 0);
    cand[t] = q;

    for (int th = 0; th <= max_theta; ++th) {
        int rad = std::min(th, q - 1 - (centers[t - 1] + th));
        if (rad < best_rad) continue;

        std::int64_t sum = rad;
        bool ok = true;
        for (int v = 1; v < t; ++v) {
            const int c_prev = centers[v - 1] + th;
            const int c_curr = centers[v] + th;
            const int k0 = (c_prev + c_curr + 1) / (2 * L);
            int best_v = -1;
            int best_g = 0;
            for (int k = k0; k <= k0 + 1; ++k) {
                const int g = k * L;
                if (g <= cand[v - 1] || g >= q) continue;
                const int margin = std::min(g - 1 - c_prev, c_curr - g);
                if (margin > best_v) {
                    best_v = margin;
                    best_g = g;
                }
            }
            if (best_v < 0) {
                ok = false;
                break;
            }
            cand[v] = best_g;
            rad = std::min(rad, best_v);
            if (rad < best_rad) {
                ok = false;
                break;
            }
            sum += best_v;
        }
        if (!ok) continue;

        const bool better_rad = rad > best_rad;
        const bool better_sum = (rad == best_rad && sum > best_sum);
        const bool closer_mid = (rad == best_rad && sum == best_sum &&
                                 std::abs(th - mid_theta) < std::abs(best_theta - mid_theta));
        if (better_rad || better_sum || closer_mid) {
            best_rad = rad;
            best_sum = sum;
            best_theta = th;
            gamma = cand;
        }
    }

    theta = best_theta;
    return best_rad;
}

// Pick the smallest kappa >= ceil(log2(t)) whose intervals meet the 2^-128 noise margin, or fall back to the widest available margin.
int SelectIntervals(const Context& ctx, int t, int h, Mode mode,
                    int& theta, std::vector<int>& gamma) {
    const int q = ctx.q();
    const int r = ctx.logN() + 1;
    int kappa_min = 1;
    while ((std::int64_t{1} << kappa_min) < t) ++kappa_min;

    constexpr double TAIL_128 = 13.10862617448018; // erfc(TAIL_128 / sqrt(2)) = 2^-128
    int full_theta = 0;
    std::vector<int> full_gamma;
    const int max_rad = AlignIntervals(q, t, r, full_theta, full_gamma);
    if (max_rad < 0)
        throw std::invalid_argument("failed to construct interval partition for t");

    gamma.clear();
    for (int kappa = kappa_min; kappa <= r; ++kappa) {
        int cand_theta = 0;
        std::vector<int> cand_gamma;
        const int rad = AlignIntervals(q, t, kappa, cand_theta, cand_gamma);
        if (rad < 0) continue;
        const double target = TAIL_128 * NoiseStddev(ctx, mode, t, h, kappa);
        if (static_cast<double>(rad) + 0.5 >= target || rad == max_rad) {
            theta = cand_theta;
            gamma = std::move(cand_gamma);
            break;
        }
    }
    if (static_cast<int>(gamma.size()) != t + 1)
        throw std::invalid_argument("failed to construct interval partition for t");

    int g = q;
    for (int v = 1; v < t; ++v) g = std::gcd(g, gamma[v]);
    int num_br = 0;
    while ((std::int64_t(g) << num_br) < q) ++num_br;
    return num_br;
}

// Build the test polynomial for the i-th blind rotation in SV mode by encoding the table values directly.
RingElement BuildSVTestVector(const Context& ctx, const LookupTable& lut, int h,
                              const std::vector<int>& gamma, int i) {
    const int level = std::min(i, ctx.T());
    const Ring& ring = ctx.ring(level);
    const std::int64_t step = std::int64_t{1} << (i - level);
    const int t = static_cast<int>(lut.size());
    const std::uint64_t Q = ring.modulus();
    const std::uint64_t Delta = (Q + std::uint64_t(h / 2)) / std::uint64_t(h);

    RingElement tv(ring, Form::Coeff);
    for (int v = 0; v < t; ++v) {
        const auto prod = std::uint64_t((__uint128_t(Delta) * std::uint64_t(lut[v])) % Q);
        const std::uint64_t coeff = DivPow2Mod(prod, i + 1, Q);
        for (int j = gamma[v]; j < gamma[v + 1]; ++j)
            tv.AddMonomial(-step * j, coeff);
    }
    return tv;
}

// Build the shared, table-independent test polynomial for the i-th blind rotation in MV mode.
RingElement BuildMVTestVector(const Context& ctx, int t, int h, int i) {
    const int level = std::min(i, ctx.T());
    const Ring& ring = ctx.ring(level);
    const std::int64_t step = std::int64_t{1} << (i - level);
    const int q = ctx.q();
    const std::uint64_t Q = ring.modulus();
    const std::uint64_t Delta = (Q + std::uint64_t(h / 2)) / std::uint64_t(h);

    RingElement tv(ring, Form::Coeff);
    if ((q % t) == 0) {
        const std::uint64_t scale = DivPow2Mod(Delta, i + 1, Q);
        const int box = q / t;
        for (int j = 0; j < box; ++j)
            tv.AddMonomial(-step * j, scale);
    } else {
        // When t does not divide q, initialize U_i over [0, N_i) and multiply by lut[v] - lut[v - 1] in BuildFactor.
        const std::uint64_t scale = DivPow2Mod(Delta, i + 2, Q);
        const int N_i = q >> (i + 1);
        for (int u = 0; u < N_i; ++u)
            tv.AddMonomial(-step * u, scale);
    }
    return tv;
}

// Build the plaintext multiplier for one lookup table in MV mode.
// Use table values directly for equal-width intervals, and adjacent differences when interval lengths vary.
RingElement BuildFactor(const Ring& ring, const LookupTable& lut,
                        const std::vector<int>& gamma, bool divides, std::int64_t step) {
    const int t = static_cast<int>(lut.size());
    const std::uint64_t Q = ring.modulus();
    RingElement factor(ring, Form::Coeff);

    if (divides) {
        for (int v = 0; v < t; ++v)
            factor.AddMonomial(-step * gamma[v], std::uint64_t(lut[v]) % Q);
    } else {
        for (int v = 0; v < t; ++v) {
            const int prev = (v == 0) ? lut[t - 1] : lut[v - 1];
            const int diff = lut[v] - prev;
            if (diff > 0) {
                factor.AddMonomial(-step * gamma[v], std::uint64_t(diff) % Q);
            } else if (diff < 0) {
                factor.AddMonomial(-step * gamma[v], NegMod(std::uint64_t(-diff) % Q, Q));
            }
        }
    }
    return factor;
}

// Combine the rotated accumulators into an LWE encryption of f(x), then switch back to the base key and modulus.
LWECiphertext EvalLUT(const Context& ctx, const LWEKeySwitchKey& ksk,
                      const std::vector<GLWECiphertext>& accs, const LookupTable& lut,
                      int h, const std::vector<int>& gamma, Mode mode) {
    const int num_br = static_cast<int>(accs.size());
    const int q = ctx.q();
    const int t = static_cast<int>(lut.size());
    const std::uint64_t Q = ctx.Q();
    const std::uint64_t Delta = (Q + std::uint64_t(h / 2)) / std::uint64_t(h);

    std::uint64_t sum_f = 0;
    for (int v = 0; v < t; ++v)
        sum_f += std::uint64_t(gamma[v + 1] - gamma[v]) * std::uint64_t(lut[v]);
    const auto prod = std::uint64_t((__uint128_t(Delta) * sum_f) % Q);
    const std::uint64_t mean = DivPow2Mod(prod, ctx.logN() + 1, Q);

    LWECiphertext lwe(ctx.k() * ctx.N(), Q, mean);
    if (mode == Mode::MV) {
        const bool divides = ((q % t) == 0);
        for (int i = 0; i < num_br; ++i) {
            const int level = std::min(i, ctx.T());
            const std::int64_t step = std::int64_t{1} << (i - level);
            RingElement factor = BuildFactor(ctx.ring(level), lut, gamma, divides, step);
            factor.ToNTT();
            GLWECiphertext acc_alpha = factor * accs[i];
            acc_alpha.ToCoeff();
            lwe += acc_alpha.SampleExtract(0, 1 << level);
        }
    } else {
        for (int i = 0; i < num_br; ++i)
            lwe += accs[i].SampleExtract(0, 1 << std::min(i, ctx.T()));
    }

    lwe.ModSwitch(ctx.Q_ks());
    LWECiphertext out = ksk.KeySwitch(lwe);
    out.ModSwitch(std::uint64_t(q));
    return out;
}

void ValidateLUT(const LookupTable& lut, int t, int h) {
    const bool bad_range = std::any_of(lut.begin(), lut.end(), [&](int v) {
        return v < 0 || v >= h;
    });
    if (static_cast<int>(lut.size()) != t || bad_range)
        throw std::invalid_argument("each LookupTable must map Z_t -> Z_h");
}

} // namespace

EvaluationKey::EvaluationKey(const Context& context, BlindRotationKey brk, LWEKeySwitchKey ksk)
    : ctx(context), br_key(std::move(brk)), ks_key(std::move(ksk)) {
    if (!ctx)
        throw std::invalid_argument("EvaluationKey requires an initialized Context");
    const int kN = ctx.k() * ctx.N();
    if (br_key.n() != ctx.n() || br_key.T() != ctx.T() ||
        ks_key.n() != ctx.n() || ks_key.src_n() != kN ||
        ks_key.logQ_ks() != ctx.logQ_ks() || ks_key.logB_ks() != ctx.logB_ks()) {
        throw std::invalid_argument("evaluation key parameters do not match Context");
    }
    for (int level = 0; level <= ctx.T(); ++level) {
        const Ring& subring = ctx.ring(level);
        const int cols = (ctx.k() << level) + 1;
        const int rows = cols * ctx.d();
        for (int p = 0; p < ctx.n(); ++p) {
            const ExtendedGGSWCiphertext& key = br_key.key(level, p);
            if (!SameRing(key.ring(), subring) || key.cols() != cols ||
                key.rows() != rows || key.logB() != ctx.logB()) {
                throw std::invalid_argument(
                    "BlindRotationKey subring parameters do not match Context");
            }
        }
    }
}

EvaluationKey EvaluationKey::Generate(const Context& context, const LWESecretKey& sk,
                                      RandomGenerator& rng) {
    if (sk.n() != context.n())
        throw std::invalid_argument("wrong LWE secret key dimension");

    const GLWESecretKey glwe_sk = GLWESecretKey::Generate(context, rng);
    BlindRotationKey brk = BlindRotationKey::Generate(context, sk, glwe_sk, rng);
    LWEKeySwitchKey ksk(context, glwe_sk.ExtractLWEKey(), sk, rng);
    return EvaluationKey(context, std::move(brk), std::move(ksk));
}

const Context& EvaluationKey::context() const {
    if (!ctx) throw std::logic_error("EvaluationKey has no associated Context");
    return ctx;
}

LWECiphertext EvaluationKey::Bootstrap(const LWECiphertext& ct, const LookupTable& lut,
                                       int t, int h) const {
    const Context& c = context();
    if (ct.n() != c.n() || ct.q() != std::uint64_t(c.q()))
        throw std::invalid_argument("wrong input LWE ciphertext dimension or modulus");
    if (t < 2 || t > c.N() || h < 2 || h > c.N())
        throw std::invalid_argument("plaintext moduli t and h must lie in [2, N]");
    ValidateLUT(lut, t, h);

    int theta = 0;
    std::vector<int> gamma;
    const int num_br = SelectIntervals(c, t, h, Mode::SV, theta, gamma);

    // Add offset theta to the LWE phase so message 0's interval starts at 0 instead of wrapping around mod q.
    LWECiphertext shifted_ct = ct + std::uint64_t(theta);

    std::vector<GLWECiphertext> accs(num_br);
#ifdef _OPENMP
    const int br_threads = std::max(1, std::min(omp_get_max_threads(), num_br));
#pragma omp parallel for schedule(dynamic, 1) num_threads(br_threads)
#endif
    for (int i = 0; i < num_br; ++i) {
        const int level = std::min(i, c.T());
        const int step = 1 << (i - level);
        const RingElement tv = BuildSVTestVector(c, lut, h, gamma, i);
        accs[i] = br_key.BlindRotate(c, shifted_ct, tv, level, step);
    }
    return EvalLUT(c, ks_key, accs, lut, h, gamma, Mode::SV);
}

std::vector<LWECiphertext> EvaluationKey::Bootstrap(const LWECiphertext& ct,
                                                    const std::vector<LookupTable>& luts,
                                                    int t, int h, Mode mode) const {
    const Context& c = context();
    if (ct.n() != c.n() || ct.q() != std::uint64_t(c.q()))
        throw std::invalid_argument("wrong input LWE ciphertext dimension or modulus");
    if (luts.empty())
        throw std::invalid_argument("at least one LookupTable is required");
    if (t < 2 || t > c.N() || h < 2 || h > c.N())
        throw std::invalid_argument("plaintext moduli t and h must lie in [2, N]");
    for (const auto& lut : luts)
        ValidateLUT(lut, t, h);

    std::vector<LWECiphertext> outs(luts.size());
    if (mode == Mode::SV) {
        for (std::size_t alpha = 0; alpha < luts.size(); ++alpha)
            outs[alpha] = Bootstrap(ct, luts[alpha], t, h);
        return outs;
    }

    int theta = 0;
    std::vector<int> gamma;
    const int num_br = SelectIntervals(c, t, h, Mode::MV, theta, gamma);

    // Add offset theta to the LWE phase so message 0's interval starts at 0 instead of wrapping around mod q.
    LWECiphertext shifted_ct = ct + std::uint64_t(theta);

    std::vector<GLWECiphertext> accs(num_br);
#ifdef _OPENMP
    const int br_threads = std::max(1, std::min(omp_get_max_threads(), num_br));
#pragma omp parallel for schedule(dynamic, 1) num_threads(br_threads)
#endif
    for (int i = 0; i < num_br; ++i) {
        const int level = std::min(i, c.T());
        const int step = 1 << (i - level);
        const RingElement tv = BuildMVTestVector(c, t, h, i);
        accs[i] = br_key.BlindRotate(c, shifted_ct, tv, level, step);
        // Convert to NTT once so MV mode can reuse the accumulator across all tables.
        accs[i].ToNTT();
    }

    if (luts.size() == 1) {
        outs[0] = EvalLUT(c, ks_key, accs, luts[0], h, gamma, Mode::MV);
    } else {
#ifdef _OPENMP
        const int mv_threads = std::max(1, std::min(omp_get_max_threads(), static_cast<int>(luts.size())));
#pragma omp parallel for schedule(dynamic, 1) num_threads(mv_threads)
#endif
        for (std::ptrdiff_t alpha = 0; alpha < static_cast<std::ptrdiff_t>(luts.size()); ++alpha)
            outs[alpha] = EvalLUT(c, ks_key, accs, luts[alpha], h, gamma, Mode::MV);
    }
    return outs;
}

} // namespace SubringFDFB
