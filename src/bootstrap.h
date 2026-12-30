#pragma once

#include "glwe.h"

namespace SubringFDFB {

using LookupTable = std::vector<int>;

class EvaluationKey {
public:
    EvaluationKey() = default;
    EvaluationKey(const Context& context, BlindRotationKey brk, LWEKeySwitchKey ksk);

    static EvaluationKey Generate(const Context& context, const LWESecretKey& sk,
                                  RandomGenerator& rng);

    LWECiphertext Bootstrap(const LWECiphertext& ct, const LookupTable& lut, int t, int h) const;
    std::vector<LWECiphertext> Bootstrap(const LWECiphertext& ct,
                                         const std::vector<LookupTable>& luts,
                                         int t, int h, Mode mode = Mode::MV) const;

    const Context& context() const;
    const BlindRotationKey& brk() const { return br_key; }
    const LWEKeySwitchKey& ksk() const { return ks_key; }

private:
    Context ctx;
    BlindRotationKey br_key;
    LWEKeySwitchKey ks_key;
};

} // namespace SubringFDFB
