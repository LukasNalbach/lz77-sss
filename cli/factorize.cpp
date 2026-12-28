/**
 * part of LukasNalbach/lz77-sss
 *
 * MIT License
 *
 * Copyright (c) Lukas Nalbach
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#include <filesystem>
#include <iostream>
#include <optional>
#include <string>

#include <omp.h>

#include <lz77_sss/inst.hpp>
#include <lz77_sss/misc/fasta_interleaver.hpp>
#include <lz77_sss/misc/huffman.hpp>
#include <lz77_sss/misc/text_reader.hpp>

#include "modes.hpp"

namespace {

struct options {
    std::string mode;
    bool exact = false;
    std::string input_file_path;
    std::string output_file_path;
    uint16_t num_threads = 1;
    text_encoding encoding = auto_encoding;
    fasta_mode fasta = fasta_auto;
    lz77_sss::transform_mode transf_mode = lz77_sss::default_transf_mode;
    range_ds_kind range_ds = lz77_sss::parameters { }.range_ds;
    lz77_sss::exact_algorithm exact_alg = lz77_sss::parameters { }.exact_alg;
};

void help(const std::string& mode, bool exact, std::string message)
{
    if (message != "") std::cout << message << std::endl;
    std::cout << "usage: lz77-sss " << mode << " [options] <input_file>" << std::endl;
    std::cout << " -o <output_file>  output file (default: <input_file>" << (exact ? ".lz77-exact" : ".lz77-aprx")
              << ")" << std::endl;
    std::cout << " -t <threads>      number of threads (default: all)" << std::endl;
    std::cout << " -enc <encoding>   how the text is kept in memory (default: auto):" << std::endl;
    std::cout << "                   plain   one byte per character (fastest)" << std::endl;
    std::cout << "                   packed  fewer bits per character for small alphabets" << std::endl;
    std::cout << "                   split   fewer bits for frequent characters (slowest)" << std::endl;
    std::cout << "                   auto    packed or split " << (exact ? "for small alphabets" : "if that saves memory")
              << ", else plain" << std::endl;
    std::cout << " -fasta <mode>     handle the header lines of FASTA files separately from" << std::endl;
    std::cout << "                   the sequences: on, off or auto (default: auto, on for" << std::endl;
    std::cout << "                   FASTA files)" << std::endl;

    if (exact) {
        std::cout << " -alg <algorithm>  exact algorithm (default: auto):" << std::endl;
        std::cout << "                   sss     string synchronizing sets, for repetitive texts" << std::endl;
        std::cout << "                   sa      suffix array, needs about 9 bytes per character" << std::endl;
        std::cout << "                   auto    sa if it needs at most "
                  << std::round(100 * (lz77_sss::max_sa_peak_ratio - 1)) << " % more memory than sss," << std::endl;
        std::cout << "                           else sss" << std::endl;
        std::cout << " -r <range_ds>     range data structure (default: d-swsg):" << std::endl;
        std::cout << "                   swsg    static weighted square grid" << std::endl;
        std::cout << "                   swkdt   static weighted k-d tree" << std::endl;
        std::cout << "                   sdsg    semi-dynamic square grid (single-threaded)" << std::endl;
        std::cout << "                   d-...   one structure per character, e.g. d-swsg" << std::endl;
    }

    std::cout << " -h                show help" << std::endl;
    exit(-1);
}

options parse_options(int argc, char** argv)
{
    options opt;
    opt.mode = argv[0];
    opt.exact = opt.mode != "aprx";
    opt.transf_mode = opt.mode == "exact-samples" ? lz77_sss::with_interval_samples : lz77_sss::without_interval_samples;
    opt.num_threads = omp_get_max_threads();
    auto fail = [&](std::string message) { help(opt.mode, opt.exact, message); };
    if (argc == 1) fail("");
    int arg_idx = 1;

    while (arg_idx < argc - 1) {
        std::string arg = argv[arg_idx++];

        // returns the parameter of the option arg
        auto parameter = [&]() -> std::string {
            if (arg_idx >= argc - 1) fail("error: missing parameter after " + arg + " option");
            return argv[arg_idx++];
        };

        if (arg == "-o") {
            opt.output_file_path = parameter();
        } else if (arg == "-t") {
            opt.num_threads = std::max<uint16_t>(1, atoi(parameter().c_str()));
            if (opt.num_threads > omp_get_max_threads()) fail("error: requested too many threads");
        } else if (arg == "-enc") {
            opt.encoding = parse_text_encoding(parameter(), fail);
        } else if (arg == "-fasta") {
            opt.fasta = parse_fasta_mode(parameter(), fail);
        } else if (opt.exact && arg == "-alg") {
            const std::string alg = parameter();

            if (alg == "auto") {
                opt.exact_alg = lz77_sss::auto_select;
            } else if (alg == "sss") {
                opt.exact_alg = lz77_sss::sss_based;
            } else if (alg == "sa") {
                opt.exact_alg = lz77_sss::sa_based;
            } else {
                fail("error: unknown exact algorithm '" + alg + "'");
            }
        } else if (opt.exact && arg == "-r") {
            const std::string range_ds = parameter();
            std::optional<range_ds_kind> kind = range_ds_by_name(range_ds);
            if (!kind) fail("error: unknown range data structure '" + range_ds + "'");
            opt.range_ds = *kind;
        } else if (arg == "-h") {
            fail("");
        } else {
            fail("error: unrecognized '" + arg + "' option");
        }
    }

    opt.input_file_path = argv[argc - 1];
    if (opt.input_file_path == "-h") fail("");
    if (opt.input_file_path[0] == '-') fail("error: missing <input_file>");
    if (opt.output_file_path == "") opt.output_file_path = opt.input_file_path + (opt.exact ? ".lz77-exact" : ".lz77-aprx");
    return opt;
}

}

int factorize(int argc, char** argv)
{
    auto time_start = now();
    options opt = parse_options(argc, argv);
    direct_ifstream input_file(opt.input_file_path);
    direct_ofstream output_file(opt.output_file_path);

    if (!input_file.good()) {
        std::cout << "error: could not read " << opt.input_file_path << std::endl;
        exit(-1);
    }

    if (!output_file.good()) {
        std::cout << "error: could not write to " << opt.output_file_path << std::endl;
        exit(-1);
    }

    uint64_t n = std::filesystem::file_size(opt.input_file_path);
    fasta_headers headers;
    input_file.close();
    std::cout << "computing " << (opt.exact ? "" : "an approximation of ") << "the LZ77 parsing of " << opt.input_file_path
              << " (" << format_size(n) << ") with " << format_threads(opt.num_threads);
    if (opt.exact) std::cout << (opt.transf_mode == lz77_sss::with_interval_samples ? ", with" : ", without") << " interval samples";
    std::cout << std::endl << "output: " << opt.output_file_path << std::endl;

    with_text_from_file(opt.input_file_path, n, opt.encoding, opt.exact ? exact_factorization : aprx_factorization, opt.fasta,
        headers, opt.num_threads, true, [&](auto T) {
        huff_factor_writer writer(output_file, n);
        auto sink = [&](auto f) { writer.add(f); };
        lz77_sss::parameters params { .num_threads = opt.num_threads, .fact_mode = lz77_sss::auto_gaps,
            .transf_mode = opt.transf_mode, .range_ds = opt.range_ds, .exact_alg = opt.exact_alg };

        auto factorize_text = [&](auto text, auto out) {
            if (opt.exact) lz77_sss::factorize_exact(text, out, params);
            else lz77_sss::factorize_approximate(text, out, params);
        };

        fasta_interleaver interleaver(std::move(headers), sink, [&](char* text, uint64_t size, auto out) {
            factorize_text(lz77_sss::direct_text(text, size), out);
        }, true);

        params.log = true;
        params.time_start = time_start;
        params.log_factor_count = false;
        factorize_text(T, [&](auto f) { interleaver.add(f); });
        interleaver.finish();
        writer.finish();

        std::cout << "z = " << format_number(interleaver.num_factors()) << ", n/z = "
                  << format_ratio(n / (double) std::max<uint64_t>(1, interleaver.num_factors())) << std::endl;
    });

    output_file.close();

    uint64_t output_file_size = std::filesystem::file_size(opt.output_file_path);
    std::cout << "output size: " << format_size(output_file_size) << std::endl;
    std::cout << "compression ratio = " << format_ratio(n / (double) output_file_size) << std::endl;
    return 0;
}
