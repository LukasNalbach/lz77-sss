The command-line tools of lz77-sss (`lz77-sss` and `ssszip`) as executables. `ssszip` compresses a file with an LZ77 factorization and a general-purpose compressor such as bsc or xz, which has to be installed.

**Files**

- `linux`: run on any x86-64 Linux
- `windows`: run on Windows 10 or later
- `darwin`: run on macOS 15 or later, `arm64` on Apple silicon and `x86_64` on Intel; if macOS blocks the downloaded executables, unblock them with `xattr -d com.apple.quarantine <file>`
- `x86-64-v3`: for CPUs with AVX2 (Intel since 2013, AMD since 2017)
- `x86-64-v2`: for older CPUs
- `source`: the sources (commit @COMMIT@) with all submodules

Except for the compressor that `ssszip` calls, nothing needs to be installed. The licenses are in `licenses/` of each package, and `SHA256SUMS` lists the checksums.
