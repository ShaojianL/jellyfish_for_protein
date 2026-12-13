#include "kmer.h"

#include <string.h>

const char amino_acids[AMINO_ACID_COUNT + 1] = "ACDEFGHIKLMNPQRSTVWY";
const unsigned char amino_groups[AMINO_ACID_COUNT] = {
    0, 7, 4, 4, 1, 5, 3, 0, 3, 0, 0, 2, 6, 2, 3, 2, 2, 0, 1, 1
};

int amino_group(int character)
{
    const char *position;
    if (character >= 'a' && character <= 'z')
        character -= 'a' - 'A';
    position = strchr(amino_acids, character);
    if (position == NULL || *position == '\0')
        return -1;
    return amino_groups[position - amino_acids];
}

void kmer_init(KmerWindow *window, unsigned int length)
{
    window->length = length;
    window->mask = (UINT64_C(1) << (3 * length)) - 1;
    kmer_reset(window);
}

void kmer_reset(KmerWindow *window)
{
    window->value = 0;
    window->valid = 0;
}

int kmer_push(KmerWindow *window, unsigned int group, uint64_t *value)
{
    window->value = ((window->value << 3) | group) & window->mask;
    if (window->valid < window->length)
        ++window->valid;
    if (window->valid < window->length)
        return 0;
    *value = window->value;
    return 1;
}

void kmer_string(uint64_t value, unsigned int length, char *output)
{
    output[length] = '\0';
    while (length > 0) {
        output[--length] = (char)('0' + (value & 7));
        value >>= 3;
    }
}
