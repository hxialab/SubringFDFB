#pragma once

#include "lwe.h"

namespace SubringFDFB {

class GLWECiphertext;

class GLWESecretKey {
public:
    GLWESecretKey() = default;
    GLWESecretKey(int k, int N, std::vector<int> s);
    GLWESecretKey(const Context& context, std::vector<int> s, int level = 0);

    static GLWESecretKey Generate(const Context& context, RandomGenerator& rng);
    static GLWESecretKey Generate(int k, int N, RandomGenerator& rng);

    GLWECiphertext Encrypt(const RingElement& poly, RandomGenerator& rng) const;
    GLWECiphertext Encrypt(const std::vector<int>& m, int t, RandomGenerator& rng) const;
    RingElement Decrypt(const GLWECiphertext& ct) const;
    std::vector<int> Decrypt(const GLWECiphertext& ct, int t) const;

    int k() const { return dim; }
    int N() const { return deg; }
    int level() const { return subring_level; }
    const std::vector<int>& coeffs() const { return values; }
    const Context& context() const;

    LWESecretKey ExtractLWEKey() const;
    GLWESecretKey ExtractSubringKey(int rel_level) const;
    std::vector<RingElement> ToNTT(const Ring& ring) const;

private:
    Context ctx;
    int subring_level = 0;
    int dim = 0;
    int deg = 0;
    std::vector<int> values;
};

class GLWECiphertext {
public:
    GLWECiphertext() = default;

    GLWECiphertext(const Ring& ring, int k, Form form = Form::Coeff) {
        if (k < 1)
            throw std::invalid_argument("GLWECiphertext dimension k must be >= 1");
        polys.assign(k + 1, RingElement(ring, form));
    }

    int k() const {
        return static_cast<int>(polys.size()) - 1;
    }

    int size() const {
        return static_cast<int>(polys.size());
    }

    int N() const {
        return polys.empty() ? 0 : polys[0].degree();
    }
    const Ring& ring() const;
    Form form() const;
    bool HasForm(Form expected) const;

    RingElement& b() { return polys[0]; }
    const RingElement& b() const { return polys[0]; }

    RingElement& a(int l) { return polys[l + 1]; }
    const RingElement& a(int l) const { return polys[l + 1]; }

    RingElement& operator[](int idx) { return polys[idx]; }
    const RingElement& operator[](int idx) const { return polys[idx]; }

    void ToNTT();
    void ToCoeff();

    GLWECiphertext& operator+=(const GLWECiphertext& rhs);
    GLWECiphertext& operator-=(const GLWECiphertext& rhs);
    GLWECiphertext& operator*=(const RingElement& plain);
    GLWECiphertext operator-() const;

    friend GLWECiphertext operator+(GLWECiphertext lhs, const GLWECiphertext& rhs) {
        lhs += rhs;
        return lhs;
    }

    friend GLWECiphertext operator-(GLWECiphertext lhs, const GLWECiphertext& rhs) {
        lhs -= rhs;
        return lhs;
    }

    friend GLWECiphertext operator*(GLWECiphertext ct, const RingElement& plain) {
        ct *= plain;
        return ct;
    }

    friend GLWECiphertext operator*(const RingElement& plain, GLWECiphertext ct) {
        ct *= plain;
        return ct;
    }

    LWECiphertext SampleExtract(int pos = 0, int stride = 1) const;
    GLWECiphertext GenSampleExtract(const Context& ctx, int level, int pos = 0) const;

private:
    std::vector<RingElement> polys;
};

// Subring GGSW ciphertext in NTT form.
// Repeated polynomial slices are stored once in storage and shared through offsets.
class ExtendedGGSWCiphertext {
public:
    ExtendedGGSWCiphertext() = default;

    int rows() const { return num_rows; }
    int cols() const { return num_cols; }
    int N() const { return base_ring ? base_ring.degree() : 0; }
    int logB() const { return gadget_logB; }
    Form form() const { return Form::NTT; }

    const Ring& ring() const {
        if (!base_ring) throw std::logic_error("uninitialized ExtendedGGSWCiphertext");
        return base_ring;
    }

    const std::uint64_t* poly(int row, int col) const {
        if (unsigned(row) >= unsigned(num_rows) || unsigned(col) >= unsigned(num_cols))
            throw std::out_of_range("ExtendedGGSWCiphertext index out of range");
        return storage.data() + offsets[row * num_cols + col];
    }

    std::size_t ByteSize() const {
        return storage.size() * sizeof(std::uint64_t) + offsets.size() * sizeof(std::uint32_t);
    }

private:
    friend class GGSWCiphertext;

    ExtendedGGSWCiphertext(const Ring& r, int rows, int cols, int logB)
        : base_ring(r),
          num_rows(rows),
          num_cols(cols),
          gadget_logB(logB),
          offsets(rows * cols, 0) {}

    Ring base_ring;
    int num_rows = 0;
    int num_cols = 0;
    int gadget_logB = 0;
    intel::hexl::AlignedVector64<std::uint64_t> storage;
    std::vector<std::uint32_t> offsets;
};

class GGSWCiphertext {
public:
    GGSWCiphertext() = default;

    GGSWCiphertext(const Ring& ring, int k, int d) : dim(k), digits(d) {
        if (k < 1 || d < 1)
            throw std::invalid_argument("GGSWCiphertext k and d must be >= 1");
        rows.assign((k + 1) * d, GLWECiphertext(ring, k, Form::Coeff));
    }

    int k() const { return dim; }
    int d() const { return digits; }
    int N() const {
        return rows.empty() ? 0 : rows[0].N();
    }

    int num_rows() const {
        return static_cast<int>(rows.size());
    }

    GLWECiphertext& row(int block, int digit) {
        return rows[block * digits + digit];
    }

    const GLWECiphertext& row(int block, int digit) const {
        return rows[block * digits + digit];
    }

    GLWECiphertext& row(int idx) {
        return rows[idx];
    }

    const GLWECiphertext& row(int idx) const {
        return rows[idx];
    }

    static GGSWCiphertext Encrypt(const Context& ctx, const GLWESecretKey& sk,
                                  int m, RandomGenerator& rng);
    ExtendedGGSWCiphertext GenSampleExtract(const Context& ctx, int level) const;

private:
    int dim = 0;
    int digits = 0;
    std::vector<GLWECiphertext> rows;
};

class BlindRotationKey {
public:
    BlindRotationKey() = default;

    static BlindRotationKey Extend(const Context& ctx,
                                   const std::vector<GGSWCiphertext>& full_brk);
    static BlindRotationKey Generate(const Context& ctx, const LWESecretKey& lwe_sk,
                                     const GLWESecretKey& glwe_sk, RandomGenerator& rng);

    GLWECiphertext BlindRotate(const Context& ctx, const LWECiphertext& ct,
                               const RingElement& tv, int level = 0, int step = 1) const;

    int T() const {
        return static_cast<int>(keys.size()) - 1;
    }

    int n() const {
        return keys.empty() ? 0 : static_cast<int>(keys[0].size());
    }

    const ExtendedGGSWCiphertext& key(int level, int p) const {
        if (level < 0 || level >= static_cast<int>(keys.size()) ||
            p < 0 || p >= static_cast<int>(keys[level].size())) {
            throw std::out_of_range("BlindRotationKey index out of range");
        }
        return keys[level][p];
    }
    std::size_t ByteSize() const;

private:
    std::vector<std::vector<ExtendedGGSWCiphertext>> keys;
};

std::vector<RingElement> GadgetDecompose(const RingElement& poly, int d, int logB);

void ExternalProduct(GLWECiphertext& out, const ExtendedGGSWCiphertext& ggsw,
                     const GLWECiphertext& glwe);
GLWECiphertext ExternalProduct(const ExtendedGGSWCiphertext& ggsw, const GLWECiphertext& glwe);

} // namespace SubringFDFB
