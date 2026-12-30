#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace SubringFDFB {

// Override GenerateBytes to supply a custom random number generator.
class RandomGenerator {
public:
    using result_type = std::uint64_t;

    static constexpr result_type min() {
        return 0;
    }

    static constexpr result_type max() {
        return std::numeric_limits<result_type>::max();
    }

    virtual ~RandomGenerator() = default;

    virtual std::uint64_t Uniform64() {
        std::uint64_t x = 0;
        GenerateBytes(&x, sizeof(x));
        return x;
    }

    result_type operator()() {
        return Uniform64();
    }

    std::uint64_t Uniform(std::uint64_t bound) {
        if (bound <= 1) return 0;
        __uint128_t prod = __uint128_t(Uniform64()) * __uint128_t(bound);
        std::uint64_t low = static_cast<std::uint64_t>(prod);
        if (low < bound) {
            const std::uint64_t thresh = (0 - bound) % bound;
            while (low < thresh) {
                prod = __uint128_t(Uniform64()) * __uint128_t(bound);
                low = static_cast<std::uint64_t>(prod);
            }
        }
        return static_cast<std::uint64_t>(prod >> 64);
    }

    int SampleTernary() {
        return static_cast<int>(Uniform(3)) - 1;
    }

    template <class RandomIt>
    void Shuffle(RandomIt first, RandomIt last) {
        const auto n = static_cast<std::uint64_t>(last - first);
        for (std::uint64_t i = n; i > 1; --i) {
            const auto a = static_cast<std::ptrdiff_t>(i - 1);
            const auto b = static_cast<std::ptrdiff_t>(Uniform(i));
            std::iter_swap(first + a, first + b);
        }
    }

    virtual void GenerateBytes(void* out, std::size_t len) = 0;
};

class PRNG : public RandomGenerator {
public:
    PRNG() : PRNG(RandomSeed()) {}
    explicit PRNG(std::uint64_t s) : init_seed(s), engine(s) {}

    std::uint64_t seed() const { return init_seed; }

    std::uint64_t Uniform64() override {
        return engine();
    }

    void GenerateBytes(void* out, std::size_t len) override {
        auto* dst = static_cast<unsigned char*>(out);
        while (len >= sizeof(std::uint64_t)) {
            const std::uint64_t w = engine();
            std::memcpy(dst, &w, sizeof(w));
            dst += sizeof(w);
            len -= sizeof(w);
        }
        if (len > 0) {
            const std::uint64_t w = engine();
            std::memcpy(dst, &w, len);
        }
    }

private:
    static std::uint64_t RandomSeed() {
        std::random_device rd;
        return (std::uint64_t(rd()) << 32) ^ std::uint64_t(rd());
    }

    std::uint64_t init_seed;
    std::mt19937_64 engine;
};

// Discrete Gaussian sampler over [-12*sigma, 12*sigma] using a CDF table.
class GaussianSampler {
public:
    explicit GaussianSampler(double s)
        : stddev(s), radius(ComputeRadius(s)), cdf(BuildCDF(s, radius)) {}

    int Sample(RandomGenerator& rng) const {
        constexpr double INV_2_53 = 1.0 / static_cast<double>(std::uint64_t{1} << 53);
        const double u = static_cast<double>(rng.Uniform64() >> 11) * INV_2_53;
        const auto it = std::upper_bound(cdf.begin(), cdf.end(), u);
        return static_cast<int>(it - cdf.begin()) - radius;
    }

    double sigma() const { return stddev; }

private:
    static int ComputeRadius(double s) {
        if (!std::isfinite(s) || s <= 0.0 || s > 1e6)
            throw std::invalid_argument("Gaussian sigma must be finite and in (0, 1e6]");
        return static_cast<int>(12.0 * s) + 1;
    }

    static std::vector<double> BuildCDF(double s, int r) {
        const int size = 2 * r + 1;
        std::vector<double> table(size - 1);
        double sum = 0.0;
        for (int i = 0; i < size; ++i) {
            const double x = static_cast<double>(i - r);
            sum += std::exp(-x * x / (2.0 * s * s));
            if (i + 1 < size) table[i] = sum;
        }
        for (double& c : table) c /= sum;
        return table;
    }

    double stddev;
    int radius;
    std::vector<double> cdf;
};

} // namespace SubringFDFB
