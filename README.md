# Jellyfish for Protein

Jellyfish for Protein is a protein k-mer counter written in C, inspired by
Jellyfish's approach to counting nucleotide k-mers efficiently. It reads
amino acid sequences from FASTA files and counts k-mers after grouping amino
acids according to their chemical properties.

Grouping amino acids before counting reduces the number of distinct k-mers and
allows the resulting counts to represent shared biochemical characteristics,
such as hydrophobicity or charge, instead of only exact amino acid identities.

## Build and run

The program requires a C11 compiler, POSIX APIs, and `make`. Running the tests
also requires Python 3.

```sh
make
make test
```

Count grouped 2-mers and export the results as tab-separated text:

```sh
./protein-kmer count -k 2 -o counts.pkmer proteins.fasta
./protein-kmer dump counts.pkmer > counts.tsv
```

`count` supports k-mer lengths from 1 to 21. Its optional `-m BYTES` argument
sets the hash-table allocation budget in bytes (default: 67,108,864; minimum:
256). This is not a limit on total process memory: input/output buffers,
merging, and other program overhead use additional memory.

The program reads the FASTA once. If the count table reaches its budget,
sorted partial counts are written to temporary files and merged with bounded
fan-in. Temporary files are stored in a private directory under `TMPDIR`, or
`/tmp` if `TMPDIR` is unset or empty. They are removed on success or a handled
error. A crash or forced termination can leave that directory, named
`protein-kmer-*`, or an output file named `OUTPUT.tmp.*` behind; check that a
run is no longer active before removing its leftovers. The output path is
replaced only after the new results have been written successfully.

For `MAFDMAFD` and `k = 2`, `dump` prints:

```text
00	2
01	2
14	2
40	1
```

The first column is a sequence of group IDs, and the second is its count.

## Input

The program accepts protein sequences in FASTA format. Each record may contain
one or more sequence lines following its nonempty `>` header line. Empty
sequences are allowed. Letter case is ignored, as are spaces, tabs, and
carriage returns in sequence lines. An unsupported letter, `*`, or `-` breaks
the current k-mer window; no k-mer crosses it or a record boundary. Other
sequence characters and sequence data before the first header are errors.

```text
>protein_one
MAVLISDEFGHIK
>protein_two
NPQRSTVWY
```

## Amino acid groups

| Group ID | Chemical class | Amino acids | Common biological signal |
| --- | --- | --- | --- |
| 0 | Aliphatic hydrophobic | A, V, L, I, M | Transmembrane helices and buried cores |
| 1 | Aromatic | F, W, Y | Core packing, membrane interfaces, and binding pockets |
| 2 | Polar uncharged | S, T, N, Q | Soluble surfaces and glycosylation or phosphorylation motifs |
| 3 | Basic (positive) | K, R, H | Nuclear localization signals and nucleic-acid binding |
| 4 | Acidic (negative) | D, E | Soluble loops and calcium or metal coordination |
| 5 | Glycine | G | Tight turns and flexible linkers |
| 6 | Proline | P | Helix breaking and proline-rich regions |
| 7 | Cysteine | C | Disulfide-rich proteins and zinc fingers |

## Results format

The version 1 `.pkmer` file is a binary count file, not a cache of the input
sequences. It contains a 32-byte header followed by zero or more 16-byte
records:

- Header: the eight bytes `PKMER\r\n\0`, one version byte (`1`), one k byte,
  20 group-ID bytes for amino acids in `ACDEFGHIKLMNPQRSTVWY` order, and two
  reserved zero bytes.
- Each record contains an unsigned 64-bit encoded k-mer followed by an unsigned
  64-bit count, both little-endian. Records are sorted by encoded k-mer.
  Each group occupies three bits, with the first group in the most significant
  used bits. Counts are exact and overflow is reported as an error.

Optional caching of encoded input sequences remains a future consideration,
pending benchmarks on representative data.
