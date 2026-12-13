#ifndef PROTEIN_KMER_KMER_H
#define PROTEIN_KMER_KMER_H

#include <stdint.h>

enum { MAX_K = 21, AMINO_ACID_COUNT = 20 };

extern const char amino_acids[AMINO_ACID_COUNT + 1];
extern const unsigned char amino_groups[AMINO_ACID_COUNT];

typedef struct {
    uint64_t value;
    uint64_t mask;
    unsigned int length;
    unsigned int valid;
} KmerWindow;

int amino_group(int character);
void kmer_init(KmerWindow *window, unsigned int length);
void kmer_reset(KmerWindow *window);
int kmer_push(KmerWindow *window, unsigned int group, uint64_t *value);
void kmer_string(uint64_t value, unsigned int length, char *output);

#endif
