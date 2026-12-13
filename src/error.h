#ifndef PROTEIN_KMER_ERROR_H
#define PROTEIN_KMER_ERROR_H

#include <stddef.h>

enum { ERROR_SIZE = 512 };

typedef struct {
    char message[ERROR_SIZE];
} Error;

int error_set(Error *error, const char *format, ...);

#endif
