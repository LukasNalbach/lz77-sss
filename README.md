# LZ77-SSS

This repository contains parallel algorithms for the Lempel-Ziv 77 (LZ77) factorization [1] of a text. This
factorization splits the text into factors, each of which is a single symbol or a copy of an earlier part of the text.
The algorithms use string synchronizing sets [2] and are described in [3].

- The library `lz77_sss` computes the exact factorization (`factorize_exact`) or an approximation of it
  (`factorize_approximate`). `decode` computes the text from a factorization.
- The command-line tool **lz77-sss** computes and decodes the factorization of a file.
- The command-line tool **ssszip** compresses files with an LZ77 factorization and a general-purpose compressor.

The text can consist of bytes or of integers with 1, 4 or 8 bytes. The text classes of
[compact-texts](https://github.com/LukasNalbach/compact-texts) can store it with fewer bits per symbol.

## Contents

- [Build](#build)
- [Command-line tools](#command-line-tools)
- [C++ usage](#c-usage)
- [Tests](#tests)
- [References](#references)
- [License](#license)

## Build

Requirements: a C++23 compiler, CMake 3.21 or later and git. The build was tested on Ubuntu 26.04 with GCC 15.2 and
CMake 4.2.

```shell
git clone https://github.com/LukasNalbach/lz77-sss.git
cd lz77-sss
mkdir build
cd build
cmake ..
make
```

The command-line tools are written to `build/cli/` and the tests to `build/tests/`. `cmake` downloads these submodules:

- [lce](https://github.com/LukasNalbach/lce), with the patch in [patches/](patches/)
- [compact-texts](https://github.com/LukasNalbach/compact-texts)
- [string-utils](https://github.com/LukasNalbach/string-utils), which contains the build settings, helpers and further
  third-party libraries

| Option | Default | Description |
| --- | --- | --- |
| `LZ77_SSS_BUILD_CLI` | `ON` | build the command-line tools |
| `LZ77_SSS_BUILD_TESTS` | `ON` | build the tests |
| `LZ77_SSS_ENABLE_LTO` | `OFF` | link-time optimization of the executables |
| `LZ77_SSS_LCE_DIR` | `external/lce` | the directory of the lce sources |

The [README of string-utils](https://github.com/LukasNalbach/string-utils#options-and-environment-variables) describes
further options and environment variables. Examples are `LZ77_SSS_MARCH_NATIVE`, `LZ77_SSS_MARCH` (for programs that run
on other CPUs), `LZ77_SSS_STATIC_RUNTIME` and `LZ77_SSS_USE_MALLOC_COUNT`.

### macOS

Apple Clang does not include an OpenMP runtime. Install LLVM's `libomp` and the build tools with
[Homebrew](https://brew.sh):

```shell
brew install cmake ninja libomp
```

The compiler is part of Xcode and of the Command Line Tools, which `xcode-select --install` installs. Version 26 or
later is required.

Then build as described above. CMake finds `libomp` if it was installed with Homebrew or MacPorts. For any other
installation, pass its directory with `-DOpenMP_ROOT=<prefix>`. The README of
[string-utils](https://github.com/LukasNalbach/string-utils#macos) describes the differences from Linux. The build was
tested on Apple silicon with Apple Clang 21 (macOS 26).

## Command-line tools

### lz77-sss

The first argument of `lz77-sss` is the mode. `lz77-sss <mode> -h` prints the options of a mode.

| Mode | Description |
| --- | --- |
| `aprx` | writes an approximation of the factorization to `<input_file>.lz77-aprx` |
| `exact` | writes the exact factorization to `<input_file>.lz77-exact` |
| `exact-samples` | writes the exact factorization to the same file, but computes it with interval samples |
| `decode` | writes the text of a factorization |

```shell
lz77-sss exact -t 8 text.txt
lz77-sss decode text.txt.lz77-exact text.out
```

The option `-t` sets the number of threads. In the first three modes, `-enc` selects how the text is stored in memory,
and `-fasta` stores the header lines of a FASTA file separately.

### ssszip

`ssszip` compresses a file into `<input_file>.ssszip.<postcompressor>` and decompresses it with `-d`:

```shell
ssszip -t 8 text.txt
```

It first computes an LZ77 factorization and then compresses the result with another compressor, the postcompressor. The
option `-pc` selects the postcompressor (default: [bsc](https://github.com/IlyaGrebnov/libbsc)), which has to be
installed.

## C++ usage

Add lz77-sss to a CMake project and link the target `lz77_sss`:

```cmake
set(CMAKE_CXX_STANDARD 23)
set(LZ77_SSS_BUILD_CLI OFF CACHE BOOL "" FORCE)
set(LZ77_SSS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
add_subdirectory(lz77_sss/ EXCLUDE_FROM_ALL)
target_link_libraries(<your_target> PRIVATE lz77_sss)
```

### Text of bytes

```c++
#include <lz77_sss/inst.hpp>
#include <misc/repetitive_input.hpp>

int main()
{
    // generate a repetitive string
    std::mt19937_64 random(std::random_device {}());
    std::string input = generate_repetitive_input<std::string>(
        random_repetitive_params(1'000'000, random));
    std::cout << "input length: " << input.size() << std::endl;

    // compute an approximate LZ77 factorization
    std::vector<lz77_sss::factor> factorization;
    lz77_sss::factorize_approximate<>(input.data(), input.size(),
        [&](auto f) { factorization.emplace_back(f); });
    std::cout << "num. of factors: " << factorization.size() << std::endl;
    std::cout << "input length / num. of factors: "
        << input.size() / (double) factorization.size() << std::endl;

    // decode the factorization
    std::string input_decoded(input.size(), '\0');
    lz77_sss::decode(factorization.begin(), input_decoded.data(),
        input.size());
    std::cout << "decoded correctly: " << (input_decoded == input)
        << std::endl;

    // compute the exact LZ77 factorization to get the approximation ratio
    std::vector<lz77_sss::factor> exact_factorization;
    lz77_sss::factorize_exact<>(input.data(), input.size(),
        [&](auto f) { exact_factorization.emplace_back(f); });
    std::cout << "approximation ratio: "
        << factorization.size() / (double) exact_factorization.size()
        << std::endl;
}
```

### Text of integers and compact texts

`factorize_approximate` and `factorize_exact` also take a pointer to signed or unsigned integers of 1, 4 or 8 bytes.
Alternatively, they take one of these text types:

- `lz77_sss::int_direct_text` stores 4 bytes per symbol.
- `lz77_sss::int64_direct_text` stores 8 bytes per symbol.
- `lz77_sss::int_packed_text` stores ceil(log2 sigma) bits per symbol, where sigma is the alphabet size.
- `lz77_sss::int_split_text` stores fewer bits for frequent symbols.

If `sigma` is given, all values have to be smaller than `sigma`. The exact factorization may change the input while it
runs, and it restores the input before it returns.

```c++
#include <lz77_sss/inst.hpp>

int main()
{
    // a text of 32-bit integers
    std::mt19937_64 random(std::random_device {}());
    std::vector<uint32_t> input(1'000'000);
    for (uint32_t& c : input) c = random() % 1'000;

    std::vector<lz77_sss::factor> factorization;
    lz77_sss::factorize_exact(input.data(), input.size(),
        [&](auto f) { factorization.emplace_back(f); });
    std::cout << "num. of factors: " << factorization.size() << std::endl;

    std::vector<uint32_t> decoded(input.size());
    lz77_sss::decode(factorization.begin(), decoded.data(), decoded.size());
    std::cout << "decoded correctly: " << (decoded == input) << std::endl;
}
```

## Tests

```shell
build/tests/test-lz77-sss
```

The other tests in `build/tests/` check the range data structures, the Rabin-Karp fingerprints and the sample index. All
tests use random inputs. These environment variables control them:

- `LZ77_SSS_TEST_SECONDS`: the maximum time per function in seconds (default: 10)
- `LZ77_SSS_TEST_ITERATIONS`: the maximum number of inputs per function (default: 1000)
- `LZ77_SSS_TEST_SEED`: the seed of the inputs. A failed test prints its seed; run the test with this seed to repeat its
  inputs.

## References

[1] Jonas Ellert. Sublinear Time Lempel-Ziv (LZ77) Factorization. In String Processing and Information Retrieval
(SPIRE) 2023, pages 171-187. ([springer.com](https://link.springer.com/chapter/10.1007/978-3-031-43980-3_14))

[2] Dominik Kempa and Tomasz Kociumaka. String synchronizing sets: sublinear-time BWT construction and optimal LCE data
structure. In Proceedings of the 51st Annual ACM SIGACT Symposium on Theory of Computing (STOC) 2019, pages 756-767.
([arxiv.org](https://arxiv.org/abs/1904.04228))

[3] Jonas Ellert and Lukas Nalbach. Practical and Space-Efficient LZ77 and LZ Pre-Compression via String Synchronizing
Sets. Accepted at the SIAM Symposium on Algorithm Engineering and Experiments (ALENEX) 2027.
([arxiv.org](https://arxiv.org/abs/2609.30193))

## License

This project is licensed under the MIT License, see [LICENSE](LICENSE). The submodules in [external/](external/) have
their own licenses.
