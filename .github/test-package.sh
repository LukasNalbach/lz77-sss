#!/usr/bin/env bash
# tests a package of a release: factorizes and restores a file
# usage: test-package.sh <directory of the package>
set -eu
bin=$(cd "$1" && pwd)
dir=$(mktemp -d)
trap 'rm -rf "$dir"' EXIT
cd "$dir"

# a FASTA file with 20 similar sequences and a text file
awk 'BEGIN {
    srand(1); split("A C G T", symbols, " ")
    for (i = 0; i < 20000; i++) base[i] = symbols[int(rand() * 4) + 1]
    for (s = 1; s <= 20; s++) {
        printf ">sequence%d\n", s
        for (i = 0; i < 20000; i++) {
            printf "%s", (rand() < 0.001 ? symbols[int(rand() * 4) + 1] : base[i])
            if (i % 80 == 79) printf "\n"
        }
    }
}' > genome.fa

for mode in aprx exact exact-samples; do
    "$bin/lz77-sss" $mode -o factorization genome.fa
    "$bin/lz77-sss" decode factorization restored
    cmp genome.fa restored
done
echo "the package works"
