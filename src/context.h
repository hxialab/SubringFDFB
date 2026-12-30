#pragma once

#include "random.h"
#include "ring.h"

namespace SubringFDFB {

enum class Mode { SV, MV };

struct Parameters {
    int n = 0;               // LWE dimension
    int weight = 0;          // LWE secret key Hamming weight
    double sigma_lwe = 0.0;  // LWE error stddev
    int N = 0;               // Ring degree (q = 2N)
    int k = 0;               // GLWE dimension
    int T = 0;               // Subring folding threshold
    int logQ = 0;            // Bit length of NTT prime Q
    int logB = 0;            // Gadget base log2(B)
    double sigma_glwe = 0.0; // GLWE and GGSW error stddev
    int logQ_ks = 0;         // Key-switching modulus log2(Q_ks)
    int logB_ks = 0;         // Key-switching base log2(B_ks)
    double sigma_ks = 0.0;   // Key-switching error stddev

    Parameters() = default;

    Parameters(int lwe_n, int hw, double std_lwe,
               int ring_N, int glwe_k, int fold_T, int bits_Q, int bits_B, double std_glwe,
               int bits_Q_ks, int bits_B_ks, double std_ks)
        : n(lwe_n),
          weight(hw),
          sigma_lwe(std_lwe),
          N(ring_N),
          k(glwe_k),
          T(fold_T),
          logQ(bits_Q),
          logB(bits_B),
          sigma_glwe(std_glwe),
          logQ_ks(bits_Q_ks),
          logB_ks(bits_B_ks),
          sigma_ks(std_ks) {}

    int q() const {
        return 2 * N;
    }

    std::uint64_t Q_ks() const {
        return std::uint64_t{1} << logQ_ks;
    }

    int d() const {
        return (logQ + logB - 1) / logB;
    }

    int d_ks() const {
        return (logQ_ks + logB_ks - 1) / logB_ks;
    }

    int logN() const {
        int r = 0;
        while (r < 30 && (1 << r) < N) ++r;
        return r;
    }

    void Validate() const {
        auto is_pow2 = [](int x) {
            return x > 0 && (x & (x - 1)) == 0;
        };
        if (N < 2 || N > (1 << 20) || !is_pow2(N))
            throw std::invalid_argument("N must be a power of two in [2, 2^20]");
        if (n < 1 || k < 1)
            throw std::invalid_argument("LWE and GLWE dimensions must be positive");
        if (weight < 0 || weight > n)
            throw std::invalid_argument("Hamming weight must lie in [0, n]");
        if (T < 0 || T >= logN())
            throw std::invalid_argument("threshold T must lie in [0, log2(N) - 1]");
        if (logQ_ks < 1 || logQ_ks > 30)
            throw std::invalid_argument("logQ_ks must lie in [1, 30]");
        if (logB_ks < 1 || logB_ks > logQ_ks)
            throw std::invalid_argument("logB_ks must lie in [1, logQ_ks]");
        if (logQ < 16 || logQ > 60 || logQ <= logN() + 1)
            throw std::invalid_argument("logQ must lie in [max(16, log2(2N) + 1), 60]");
        if (logB < 2 || logB > logQ)
            throw std::invalid_argument("logB must lie in [2, logQ]");
        const bool valid_lwe = std::isfinite(sigma_lwe) && sigma_lwe > 0.0 && sigma_lwe <= 1e6;
        const bool valid_glwe = std::isfinite(sigma_glwe) && sigma_glwe > 0.0 && sigma_glwe <= 1e6;
        const bool valid_ks = std::isfinite(sigma_ks) && sigma_ks > 0.0 && sigma_ks <= 1e6;
        if (!valid_lwe || !valid_glwe || !valid_ks) {
            throw std::invalid_argument(
                "Gaussian standard deviations must be finite and in (0, 1e6]");
        }
    }

    void ValidateModulus(std::uint64_t Q) const {
        if (Q < 2 || (Q % std::uint64_t(2 * N)) != 1 || !intel::hexl::IsPrime(Q))
            throw std::invalid_argument("modulus Q must be a prime congruent to 1 (mod 2N)");
        if ((Q >> logQ) != 0 || (Q >> (logQ - 1)) == 0)
            throw std::invalid_argument("modulus Q bit-length must match logQ");

        // Check that d signed base-B digits cover [-Q/2, Q/2].
        const __uint128_t B = __uint128_t{1} << logB;
        __uint128_t max_pos = 0;
        __uint128_t power = 1;
        for (int j = 0; j < d(); ++j) {
            max_pos += (B / 2 - 1) * power;
            power *= B;
        }
        if (max_pos < Q / 2)
            throw std::invalid_argument("gadget base and digits do not cover [-Q/2, Q/2]");
    }

    // Default parameter sets for plaintext moduli up to 16, 32, and 64.
    static Parameters Preset(int t, int h, Mode mode = Mode::SV) {
        const bool sv = (mode == Mode::SV);
        if (t < 2 || t > 64 || h < 2 || h > 64) {
            throw std::invalid_argument(
                "Preset expects t and h in [2, 64]; construct Parameters directly for larger moduli");
        }

        const int bound = (t > h) ? t : h;
        Parameters p;
        if (bound <= 16) {
            p = Parameters(845, 128, 3.19, 1024, 2, 2, 48, sv ? 25 : 17, 3.19, 20, 5, 3.19);
        } else if (bound <= 32) {
            p = Parameters(885, 128, 3.19, 2048, 1, 3, 50, sv ? 26 : 17, 3.19, 21, 5, 3.19);
        } else {
            p = Parameters(926, 128, 3.19, 4096, 1, 4, sv ? 53 : 52, sv ? 27 : 18, 3.19, 22, 5, 3.19);
        }
        p.Validate();
        return p;
    }
};

class Context {
public:
    Context() = default;

    explicit Context(const Parameters& params, std::uint64_t Q = 0) {
        params.Validate();
        if (Q == 0) {
            const auto primes = intel::hexl::GeneratePrimes(1, params.logQ - 1, false, params.N);
            if (primes.empty())
                throw std::invalid_argument("no NTT prime of bit-length logQ found for 2N");
            Q = primes.front();
        }
        params.ValidateModulus(Q);

        // Initialize subrings R_Q^(0)..R_Q^(T) of degrees N, N/2, ..., N/2^T.
        std::vector<Ring> rings;
        rings.reserve(params.T + 1);
        for (int i = 0; i <= params.T; ++i)
            rings.emplace_back(params.N >> i, Q);

        impl = std::make_shared<const Data>(Data{
            params,
            Q,
            std::move(rings),
            GaussianSampler(params.sigma_lwe),
            GaussianSampler(params.sigma_glwe),
            GaussianSampler(params.sigma_ks),
        });
    }

    static Context Preset(int t, int h, Mode mode = Mode::SV) {
        return Context(Parameters::Preset(t, h, mode));
    }

    explicit operator bool() const {
        return static_cast<bool>(impl);
    }

    const Parameters& params() const { return state().params; }
    int n() const { return state().params.n; }
    int q() const { return state().params.q(); }
    int weight() const { return state().params.weight; }
    double sigma_lwe() const { return state().params.sigma_lwe; }
    int N() const { return state().params.N; }
    int logN() const { return state().params.logN(); }
    int k() const { return state().params.k; }
    int T() const { return state().params.T; }
    int logQ() const { return state().params.logQ; }
    std::uint64_t Q() const { return state().Q; }
    int logB() const { return state().params.logB; }
    int d() const { return state().params.d(); }
    double sigma_glwe() const { return state().params.sigma_glwe; }
    int logQ_ks() const { return state().params.logQ_ks; }
    std::uint64_t Q_ks() const { return state().params.Q_ks(); }
    int logB_ks() const { return state().params.logB_ks; }
    int d_ks() const { return state().params.d_ks(); }
    double sigma_ks() const { return state().params.sigma_ks; }

    const Ring& ring(int level = 0) const {
        return state().rings.at(level);
    }

    const GaussianSampler& lwe_sampler() const {
        return state().lwe_sampler;
    }

    const GaussianSampler& glwe_sampler() const {
        return state().glwe_sampler;
    }

    const GaussianSampler& ks_sampler() const {
        return state().ks_sampler;
    }

private:
    struct Data {
        Parameters params;
        std::uint64_t Q;
        std::vector<Ring> rings;
        GaussianSampler lwe_sampler;
        GaussianSampler glwe_sampler;
        GaussianSampler ks_sampler;
    };

    const Data& state() const {
        if (!impl) throw std::logic_error("uninitialized Context");
        return *impl;
    }

    std::shared_ptr<const Data> impl;
};

} // namespace SubringFDFB
