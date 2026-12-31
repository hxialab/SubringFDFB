# SubringFDFB

SubringFDFB is a C++ proof-of-concept implementation for the paper [Efficient and Compact Full-Domain Functional Bootstrapping via Subring Folding](https://doi.org/10.46586/tches.v2025.i4.737-762) (updated version on [IACR ePrint 2026/3672](https://eprint.iacr.org/2026/3672)).

This is academic research code, and its random number generator is not cryptographically secure.

## Dependencies

- CMake 3.20 or newer
- A C++17 compiler (GCC or Clang)
- [Intel HEXL](https://github.com/intel/hexl) 1.2.6
- OpenMP (optional)

On Ubuntu or Debian-based systems, install the compiler toolchain, CMake, and OpenMP runtime with APT:

```sh
sudo apt install build-essential cmake libomp-dev
```

On macOS, install CMake and OpenMP with [Homebrew](https://brew.sh/):

```sh
brew install cmake libomp
```

Build and install Intel HEXL from source following the [installation guide](https://github.com/intel/hexl#building-hexl).

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
```

If Intel HEXL was installed to a custom directory via `CMAKE_INSTALL_PREFIX` rather than a standard system path, pass that directory to `-DCMAKE_PREFIX_PATH` when configuring CMake.

## Tests

```sh
ctest --test-dir build --output-on-failure
```

The test suite verifies single-value (`sv`) and multi-value (`mv`) functional bootstrapping across `SET-I`, `SET-II`, and `SET-III` (`t = h = 16, 32, 64`), as well as general plaintext moduli (`t = 12, h = 9` and `t = 17, h = 7`).

## Usage

`test_fdfb` runs key generation and evaluates `--funcs=M` functions `f_0, ..., f_{M-1} : Z_t -> Z_h` across all inputs `x in [0, t)` in either single-value (`sv`, default) or multi-value (`mv`) mode:

```sh
./build/test_fdfb <t> <h> [sv|mv] [--funcs=M] [--seed=S]
```

`M` defaults to `1` in `sv` mode and `3` in `mv` mode. When `M > 1`, `sv` mode runs `M` independent single-value bootstrapping calls on the same input ciphertext, while `mv` mode evaluates all `M` functions in one multi-value bootstrapping call.

Both `test_fdfb` and `bench_fdfb` generate `f_i` (`0 <= i < M`) by cycling through three function forms with random constants, so that each test function has a concise expression printed under `[Functions]`:

- `i mod 3 = 0` (polynomial): `f_i(x) = (x^3 + ax + b) mod h`, with random `a in [1, h)` and `b in [0, h)`.
- `i mod 3 = 1` (bitwise): `f_i(x) = ((x xor (x >> 1)) + c) mod h`, with random `c in [0, h)`.
- `i mod 3 = 2` (equality): `f_i(x) = (x == r ? 1 : 0)`, with random `r in [0, t)`.

To evaluate your own functions or use custom parameters, see [Customization](#customization).

Evaluate a function over `Z_16 -> Z_16` in single-value mode with 4 OpenMP threads:

```sh
OMP_NUM_THREADS=4 ./build/test_fdfb 16 16 sv
```

Evaluate a function over `Z_32 -> Z_32` in single-value mode with 1 OpenMP thread:

```sh
OMP_NUM_THREADS=1 ./build/test_fdfb 32 32 sv
```

Evaluate 16 functions over `Z_32 -> Z_32` in multi-value mode with 8 OpenMP threads:

```sh
OMP_NUM_THREADS=8 ./build/test_fdfb 32 32 mv --funcs=16
```

Evaluate 3 functions over `Z_17 -> Z_7` in multi-value mode with 2 OpenMP threads:

```sh
OMP_NUM_THREADS=2 ./build/test_fdfb 17 7 mv --funcs=3
```

## Benchmarks

`bench_fdfb` measures bootstrapping latency over repeated random inputs (`20` trials by default, or `--trials=N`):

```sh
./build/bench_fdfb <t> <h> [sv|mv] [--funcs=M] [--trials=N] [--seed=S]
```

Run a single-threaded single-value benchmark on `Z_32 -> Z_32` over 20 trials:

```sh
OMP_NUM_THREADS=1 ./build/bench_fdfb 32 32 sv
```

Run an 8-thread multi-value benchmark for 6 functions on `Z_16 -> Z_16` over 50 trials:

```sh
OMP_NUM_THREADS=8 ./build/bench_fdfb 16 16 mv --funcs=6 --trials=50
```

## Customization

To use custom parameters or evaluate your own functions, construct `Parameters` directly, fill a `LookupTable` of length `t` with values in `[0, h)` for each function, and call `EvaluationKey::Bootstrap`.

The following example configures custom parameters and evaluates ReLU, absolute value, and sign on signed integers in `[-8, 8]` (encoded in `Z_17` with outputs in `Z_9`):

```cpp
#include "bootstrap.h"
#include <iostream>

using namespace SubringFDFB;

int main() {
    PRNG rng;

    Parameters params(
        /*n=*/885, /*weight=*/128, /*sigma_lwe=*/3.19,
        /*N=*/2048, /*k=*/1, /*T=*/3, /*logQ=*/50, /*logB=*/17, /*sigma_glwe=*/3.19,
        /*logQ_ks=*/21, /*logB_ks=*/5, /*sigma_ks=*/3.19);
    Context ctx(params);

    LWESecretKey sk = LWESecretKey::Generate(ctx, rng);
    EvaluationKey ek = EvaluationKey::Generate(ctx, sk, rng);

    // Interpret Z_17 as signed integers in [-8, 8] with outputs in Z_9 = [0, 8].
    const int t = 17, h = 9;
    LookupTable relu(t), abs_val(t), sign_bit(t);
    for (int x = 0; x < t; ++x) {
        const int v = (x <= 8) ? x : (x - t); // signed value in [-8, 8]
        relu[x] = (v > 0) ? v : 0;            // ReLU: max(0, v)
        abs_val[x] = (v >= 0) ? v : -v;       // absolute value: |v|
        sign_bit[x] = (v < 0) ? 1 : 0;        // sign indicator: 1 if v < 0, else 0
    }

    // Encrypt v = -5 (encoded as 12 mod 17) and evaluate all three tables together.
    LWECiphertext ct = sk.Encrypt(12, t, rng);
    std::vector<LWECiphertext> out = ek.Bootstrap(ct, {relu, abs_val, sign_bit}, t, h, Mode::MV);

    std::cout << sk.Decrypt(out[0], h) << " "   // 0
              << sk.Decrypt(out[1], h) << " "   // 5
              << sk.Decrypt(out[2], h) << "\n"; // 1
}
```

## Citation

```bibtex
@article{TCHES:XiaWan25,
  author  = {Han Xia and Mingsheng Wang},
  title   = {Efficient and Compact Full-Domain Functional Bootstrapping via Subring Folding},
  journal = {{IACR} Transactions on Cryptographic Hardware and Embedded Systems},
  volume  = {2025},
  number  = {4},
  pages   = {737--762},
  year    = {2025},
  doi     = {10.46586/tches.v2025.i4.737-762}
}
```
