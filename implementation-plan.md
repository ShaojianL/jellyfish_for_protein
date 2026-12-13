# Implementation Plan

## Goal

Build a C command-line program that counts protein k-mers by amino acid
chemical-property group. The program will read protein FASTA files, map amino
acids to groups, count consecutive group sequences, and report their frequencies.
The design is inspired by Jellyfish, but the input and grouping are specific to
proteins.

## Processing workflow

1. Read protein sequences from FASTA, preserving record boundaries.
2. Map each amino acid to its chemical-property group, as listed in the
   [README](README.md).
3. Encode each group using 3 bits and build consecutive k-mers with a rolling
   encoding.
4. Count each encoded k-mer in a memory-bounded hash table, spilling partial
   counts to disk when necessary.
5. Merge partial counts, if any, into a binary results file and provide a
   human-readable export.

For example, `MAFD` maps to groups `0 0 1 4`. With `k = 2`, the grouped
k-mers are `00`, `01`, and `14`, each appearing once. K-mers must never cross
FASTA record boundaries.

## Code organization

Prioritize human readability and maintainability. Keep the command-line entry
point small and separate responsibilities into focused C modules and headers:

- FASTA parsing and sequence handling.
- Amino acid grouping and rolling k-mer encoding.
- Hash-table counting and memory management.
- Temporary-file spilling, merging, and results I/O.
- Command-line argument handling.

Use clear names, small functions, explicit error handling, and documented
interfaces. Explain non-obvious algorithms and invariants without restating
obvious code. Organize tests alongside these responsibilities and avoid
unnecessary abstractions or putting the entire program in one source file.

## Implementation phases

### 1. FASTA input and grouping

- Implement a streaming FASTA reader that handles headers and multiline
  sequences without loading the entire input into memory.
- Implement the eight amino acid groups defined in the README.
- Define and document how to handle lowercase letters, empty sequences,
  ambiguous or unsupported residues, and malformed input. Unsupported residues
  must not cause k-mers to bridge across them.

### 2. K-mer counting

- Implement a rolling 3-bit encoding and a hash table of k-mer counts.
- Initially support `k` from 1 through 21, which fits in a 64-bit integer.
  Reject unsupported values clearly; consider longer k-mers later.
- Reset the rolling window at sequence boundaries and other positions that
  cannot participate in a k-mer.
- Define a count type and detect overflow rather than silently wrapping.
- Allow the hash table to grow within a configured memory budget. When it
  reaches the budget, write its partial counts to a temporary file and clear
  the table before continuing.
- After the input is consumed, merge partial counts for identical k-mers,
  including any counts still in memory. Keep the merge memory-bounded, using
  multiple merge passes if necessary.
- Read the FASTA in one pass for ordinary counting. Spilling adds temporary
  file writes and reads, but does not require rereading the FASTA.
- Surface temporary-file and disk-space errors, and clean up temporary files
  after a successful run or a handled failure.
- Start with a correct single-threaded implementation; evaluate parallel
  counting after establishing a baseline.

### 3. Results and command-line interface

- Provide options for the input FASTA, k-mer length, output path, and memory
  budget.
- Define a versioned binary results format containing grouped k-mers, counts,
  k, and enough grouping information to interpret the results.
- Provide a readable export that lists each group-code k-mer and its count.
- Report invalid arguments, input errors, and output errors clearly.

### 4. Benchmarking and optional sequence cache

- Benchmark representative datasets and repeated runs to distinguish input,
  parsing, grouping, and counting costs before optimizing.
- If input processing is a significant bottleneck, consider an optional,
  persistent binary sequence cache. Store individual amino acid codes rather
  than group codes so the cache can be reused with different grouping schemes
  and k-mer lengths.
- Define a versioned cache format that preserves sequence boundaries and
  unsupported-residue positions. Record source identity and encoding metadata
  so stale or incompatible caches can be detected and rebuilt.
- Keep the sequence cache separate from k-mer results. Include cache creation
  time and storage costs when measuring the benefit of repeated runs.
- Compare energy usage where practical; compact encoding alone does not
  guarantee lower energy consumption.

### 5. Future: raw amino acid k-mers

- Add an optional mode that counts exact amino acid sequences without chemical
  grouping, while keeping grouped counting as the default.
- Encode the 20 standard amino acids individually. Five bits per amino acid
  fit up to 12 residues in a 64-bit key; decide how to support longer k-mers
  and document the mode's limits.
- Preserve the existing FASTA boundary and unsupported-residue behavior, and
  reuse memory-bounded spilling and merging.
- Record the counting mode and encoding in the results format, preserve
  compatibility with existing grouped results, and export raw k-mers as
  amino acid letters.
- Verify raw counts against a reference implementation, including repeated
  k-mers, boundaries, unsupported residues, and forced spills.

## Verification

- Test FASTA parsing, grouping, multiline records, and sequence boundaries.
- Compare counts against a simple reference implementation for small sequences,
  including repeated k-mers, short sequences, and invalid residues.
- Test `k = 1`, `k = 21`, unsupported k values, and count overflow behavior.
- Force multiple spills with a small memory budget and verify that merging
  produces the same counts as an in-memory run, including k-mers repeated
  across spills. Test temporary-file errors and cleanup.
- Test binary result round trips and readable exports. If caching is added, test
  reuse, stale-cache detection, and equivalence with direct FASTA processing.
- Benchmark before and after performance changes using the same datasets and
  parameters.