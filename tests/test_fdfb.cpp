#include "print.h"
#include <chrono>
#include <numeric>

using namespace SubringFDFB;

namespace {

struct Options {
    int t = 0;
    int h = 0;
    Mode mode = Mode::SV;
    int funcs = 0;
    bool has_seed = false;
    std::uint64_t seed = 0;
};

int ParseInt(const std::string& s) {
    std::size_t idx = 0;
    const int v = std::stoi(s, &idx);
    if (idx != s.size())
        throw std::invalid_argument("invalid integer: " + s);
    return v;
}

std::uint64_t ParseUInt64(const std::string& s) {
    if (!s.empty() && s[0] == '-')
        throw std::invalid_argument("invalid seed: " + s);
    std::size_t idx = 0;
    const std::uint64_t v = std::stoull(s, &idx);
    if (idx != s.size())
        throw std::invalid_argument("invalid seed: " + s);
    return v;
}

Options ParseArgs(int argc, char** argv) {
    Options opt;
    std::vector<std::string> pos;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg.rfind("--funcs=", 0) == 0) {
            opt.funcs = ParseInt(arg.substr(8));
            if (opt.funcs < 1)
                throw std::invalid_argument("--funcs must be >= 1");
        } else if (arg.rfind("--seed=", 0) == 0) {
            opt.seed = ParseUInt64(arg.substr(7));
            opt.has_seed = true;
        } else if (!arg.empty() && arg[0] == '-') {
            throw std::invalid_argument("unknown option: " + arg);
        } else {
            pos.push_back(std::move(arg));
        }
    }

    if (pos.size() < 2 || pos.size() > 3)
        throw std::invalid_argument("expected domain modulus <t> and codomain modulus <h>");
    opt.t = ParseInt(pos[0]);
    opt.h = ParseInt(pos[1]);
    if (pos.size() == 3) {
        if (pos[2] == "sv") {
            opt.mode = Mode::SV;
        } else if (pos[2] == "mv") {
            opt.mode = Mode::MV;
        } else {
            throw std::invalid_argument("mode must be 'sv' or 'mv'");
        }
    }
    if (opt.funcs == 0)
        opt.funcs = (opt.mode == Mode::SV) ? 1 : 3;
    return opt;
}

void SampleTestFunctions(int t, int h, int count, PRNG& rng,
                         std::vector<LookupTable>& luts,
                         std::vector<std::string>& exprs) {
    luts.clear();
    exprs.clear();
    luts.reserve(count);
    exprs.reserve(count);

    for (int m = 0; m < count; ++m) {
        LookupTable lut(t);
        std::string expr;
        if (m % 3 == 0) {
            const int a = 1 + static_cast<int>(rng.Uniform(std::uint64_t(h - 1)));
            const int b = static_cast<int>(rng.Uniform(std::uint64_t(h)));
            std::ostringstream oss;
            oss << "(x^3 + ";
            if (a > 1) oss << a;
            oss << "x";
            if (b > 0) oss << " + " << b;
            oss << ") mod " << h;
            expr = oss.str();
            for (int x = 0; x < t; ++x) {
                const std::int64_t xm = x % h;
                const std::int64_t x3 = (((xm * xm) % h) * xm) % h;
                lut[x] = static_cast<int>((x3 + (std::int64_t(a % h) * xm) % h + b) % h);
            }
        } else if (m % 3 == 1) {
            const int c = static_cast<int>(rng.Uniform(std::uint64_t(h)));
            if (c == 0) {
                expr = "(x xor (x >> 1)) mod " + std::to_string(h);
            } else {
                expr = "((x xor (x >> 1)) + " + std::to_string(c) + ") mod " + std::to_string(h);
            }
            for (int x = 0; x < t; ++x)
                lut[x] = static_cast<int>((std::int64_t(x ^ (x >> 1)) + c) % h);
        } else {
            const int target = static_cast<int>(rng.Uniform(std::uint64_t(t)));
            expr = "(x == " + std::to_string(target) + " ? 1 : 0)";
            for (int x = 0; x < t; ++x)
                lut[x] = (x == target) ? 1 : 0;
        }
        luts.push_back(std::move(lut));
        exprs.push_back(std::move(expr));
    }
}

int Digits(int x) {
    int w = 1;
    while (x >= 10) {
        x /= 10;
        ++w;
    }
    return w;
}

std::string FormatValues(const std::vector<int>& vals, int width) {
    std::ostringstream oss;
    for (std::size_t i = 0; i < vals.size(); ++i) {
        if (i > 0) oss << ' ';
        oss << std::setw(width) << vals[i];
    }
    return oss.str();
}

double Median(std::vector<double> v) {
    const std::size_t n = v.size();
    std::sort(v.begin(), v.end());
    return (n % 2 == 1) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

} // namespace

int main(int argc, char** argv) try {
    const Options opt = ParseArgs(argc, argv);
    const int t = opt.t;
    const int h = opt.h;

    Context ctx = Context::Preset(t, h, opt.mode);
    PRNG rng = opt.has_seed ? PRNG(opt.seed) : PRNG();

    std::vector<LookupTable> luts;
    std::vector<std::string> exprs;
    SampleTestFunctions(t, h, opt.funcs, rng, luts, exprs);

    PrintContext(ctx, opt.mode, rng.seed());

    const LWESecretKey sk = LWESecretKey::Generate(ctx, rng);
    const auto kg_t0 = std::chrono::steady_clock::now();
    const EvaluationKey ek = EvaluationKey::Generate(ctx, sk, rng);
    const auto kg_elapsed = std::chrono::steady_clock::now() - kg_t0;
    const double kg_ms = std::chrono::duration<double, std::milli>(kg_elapsed).count();

    PrintKeyMaterial(ek, kg_ms);
    PrintFunctions(exprs, t, h);

    // Warm up threads before timing.
    const LWECiphertext warm_ct = sk.Encrypt(0, t, rng);
    (void)ek.Bootstrap(warm_ct, luts, t, h, opt.mode);

    const int m_cnt = static_cast<int>(luts.size());
    const int val_w = std::max(2, Digits(h - 1));
    const int tup_w = m_cnt * val_w + (m_cnt - 1);
    const std::string suffix = " (f0..f" + std::to_string(m_cnt - 1) + ")";
    const std::string exp_hdr = (m_cnt == 1) ? "expected" : ("expected" + suffix);
    const std::string dec_hdr = (m_cnt == 1) ? "decrypted" : ("decrypted" + suffix);
    const int x_w = std::max(3, Digits(t - 1) + 1);
    const int exp_w = std::max(static_cast<int>(exp_hdr.size()), tup_w);
    const int dec_w = std::max(static_cast<int>(dec_hdr.size()), tup_w);
    const int time_w = 10;

    std::cout << "[Evaluation]\n"
              << std::setw(x_w) << "x" << " | "
              << std::setw(exp_w) << exp_hdr << " | "
              << std::setw(dec_w) << dec_hdr << " | "
              << std::setw(time_w) << "time (ms)" << std::endl;
    std::cout << std::string(x_w + 1, '-') << '+'
              << std::string(exp_w + 2, '-') << '+'
              << std::string(dec_w + 2, '-') << '+'
              << std::string(time_w + 1, '-') << std::endl;

    std::vector<double> times;
    times.reserve(t);
    int passed = 0;

    for (int x = 0; x < t; ++x) {
        const LWECiphertext ct = sk.Encrypt(x, t, rng);
        if (sk.Decrypt(ct, t) != x)
            throw std::runtime_error("base LWE encryption/decryption check failed");

        const auto t0 = std::chrono::steady_clock::now();
        const std::vector<LWECiphertext> outs = ek.Bootstrap(ct, luts, t, h, opt.mode);
        const auto elapsed = std::chrono::steady_clock::now() - t0;
        const double ms = std::chrono::duration<double, std::milli>(elapsed).count();
        times.push_back(ms);

        std::vector<int> exp_vals(m_cnt);
        std::vector<int> dec_vals(m_cnt);
        bool ok = true;
        for (int i = 0; i < m_cnt; ++i) {
            exp_vals[i] = luts[i][x];
            dec_vals[i] = sk.Decrypt(outs[i], h);
            if (dec_vals[i] != exp_vals[i]) ok = false;
        }
        if (ok) ++passed;

        std::cout << std::setw(x_w) << x << " | "
                  << std::setw(exp_w) << FormatValues(exp_vals, val_w) << " | "
                  << std::setw(dec_w) << FormatValues(dec_vals, val_w) << " | "
                  << std::setw(time_w) << std::fixed << std::setprecision(2) << ms
                  << (ok ? "" : "  MISMATCH") << std::endl;
    }

    const double sum_ms = std::accumulate(times.begin(), times.end(), 0.0);
    const double mean_ms = sum_ms / static_cast<double>(times.size());
    std::cout << "\nVerified " << passed << "/" << t << " inputs"
              << " (warmup=1, mean=" << std::fixed << std::setprecision(2) << mean_ms
              << " ms, median=" << Median(times) << " ms)" << std::endl;
    return (passed == t) ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "Error: " << e.what()
              << "\nUsage: test_fdfb <t> <h> [sv|mv] [--funcs=M] [--seed=S]\n";
    return 1;
}
