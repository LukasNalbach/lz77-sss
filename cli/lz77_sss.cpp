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

#include <iomanip>
#include <iostream>
#include <string>

#include "modes.hpp"

struct cli_mode {
    std::string name;
    const char* description;
    int (*run)(int argc, char** argv);
};

const cli_mode modes[] = {
    { "aprx", aprx_description, factorize },
    { "exact", exact_description, factorize },
    { "exact-samples", exact_samples_description, factorize },
    { "decode", decode_description, decode }
};

void help(std::string message)
{
    if (message != "") std::cout << message << std::endl;
    std::cout << "usage: lz77-sss <mode> [options] ..." << std::endl;

    for (const cli_mode& mode : modes) {
        std::cout << " " << std::left << std::setw(15) << mode.name << mode.description << std::endl;
    }

    std::cout << "lz77-sss <mode> -h shows the options of a mode" << std::endl;
    exit(-1);
}

int main(int argc, char** argv)
{
    if (argc == 1) help("");
    const std::string name = argv[1];
    if (name == "-h") help("");

    for (const cli_mode& mode : modes) {
        if (mode.name == name) return mode.run(argc - 1, argv + 1);
    }

    help("error: unknown mode '" + name + "'");
}
