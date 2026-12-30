#pragma once

#include "bootstrap.h"
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace SubringFDFB {

inline void PrintContext(const Context& ctx, std::ostream& os = std::cout) {
    const auto flags = os.flags();
    const auto prec = os.precision();

    int q_bits = 0;
    for (std::uint64_t x = ctx.Q(); x != 0; x >>= 1) ++q_bits;

    std::ostringstream folding;
    if (ctx.T() == 0) {
        folding << "T = 0 (R^(0), degree " << ctx.N() << ")";
    } else {
        folding << "T = " << ctx.T() << " (R^(0)..R^(" << ctx.T() << "), degrees "
                << ctx.N() << ".." << (ctx.N() >> ctx.T()) << ")";
    }

    os << "[Context]\n"
       << std::defaultfloat
       << "  Base LWE        : n = " << ctx.n() << ", q = " << ctx.q()
       << ", weight = " << ctx.weight()
       << ", sigma_lwe = " << ctx.sigma_lwe() << "\n"
       << "  GLWE / GGSW     : N = " << ctx.N() << ", k = " << ctx.k()
       << ", Q = " << ctx.Q() << " (" << q_bits << "-bit)"
       << ", B = 2^" << ctx.logB() << " (d = " << ctx.d() << ")"
       << ", sigma_glwe = " << ctx.sigma_glwe() << "\n"
       << "  Subring Folding : " << folding.str() << "\n"
       << "  Key Switching   : Q_ks = 2^" << ctx.logQ_ks()
       << ", B_ks = 2^" << ctx.logB_ks() << " (d_ks = " << ctx.d_ks() << ")"
       << ", sigma_ks = " << ctx.sigma_ks() << std::endl;

    os.flags(flags);
    os.precision(prec);
}

inline void PrintContext(const Context& ctx, Mode mode, std::uint64_t seed,
                         std::ostream& os = std::cout) {
    PrintContext(ctx, os);
    int threads = 1;
#ifdef _OPENMP
    threads = std::max(1, omp_get_max_threads());
#endif
    const char* mode_label = (mode == Mode::SV) ? "SV (Single-Value)" : "MV (Multi-Value)";
    os << "  Bootstrapping   : " << mode_label
       << ", threads = " << threads << ", seed = " << seed << std::endl;
}

inline void PrintKeyMaterial(const EvaluationKey& ek, double keygen_ms = -1.0,
                             std::ostream& os = std::cout) {
    const auto flags = os.flags();
    const auto prec = os.precision();

    const Context& ctx = ek.context();
    const std::size_t brk_polys = std::size_t(ctx.n()) * (ctx.k() + 1) * (ctx.k() + 1) * ctx.d();
    const double brk_bits = static_cast<double>(brk_polys) * ctx.N() * ctx.logQ();
    const auto brk_mb = static_cast<std::size_t>(std::ceil(brk_bits / 8e6));
    const double ext_mib = static_cast<double>(ek.brk().ByteSize()) / (1024.0 * 1024.0);
    const double ksk_mib = static_cast<double>(ek.ksk().ByteSize()) / (1024.0 * 1024.0);

    os << std::fixed << std::setprecision(1)
       << "  Key Material    : BRK = " << brk_mb << " MB"
       << ", ExtBRK = " << ext_mib << " MiB"
       << ", KSK = " << ksk_mib << " MiB";
    if (keygen_ms >= 0.0)
        os << ", KeyGen = " << keygen_ms << " ms";
    os << "\n" << std::endl;

    os.flags(flags);
    os.precision(prec);
}

inline void PrintFunctions(const std::vector<std::string>& exprs, int t, int h,
                           std::ostream& os = std::cout) {
    std::ostringstream fn_list;
    if (exprs.size() <= 3) {
        for (std::size_t i = 0; i < exprs.size(); ++i) {
            if (i > 0) fn_list << ", ";
            fn_list << "f" << i;
        }
    } else {
        fn_list << "f0, ..., f" << (exprs.size() - 1);
    }

    os << "[Functions]\n"
       << "  " << fn_list.str() << " : Z_" << t << " -> Z_" << h << "\n";
    for (std::size_t i = 0; i < exprs.size(); ++i)
        os << "  f" << i << "(x) = " << exprs[i] << "\n";
    os << std::endl;
}

inline void PrintFunctions(const std::vector<LookupTable>& luts, int t, int h,
                           std::ostream& os = std::cout) {
    std::vector<std::string> rows;
    rows.reserve(luts.size());
    for (const auto& lut : luts) {
        std::ostringstream oss;
        oss << "[";
        for (std::size_t i = 0; i < lut.size(); ++i) {
            if (i > 0) oss << ", ";
            oss << lut[i];
        }
        oss << "]";
        rows.push_back(oss.str());
    }
    PrintFunctions(rows, t, h, os);
}

} // namespace SubringFDFB
