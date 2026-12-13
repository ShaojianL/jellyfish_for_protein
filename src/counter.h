#ifndef PROTEIN_KMER_COUNTER_H
#define PROTEIN_KMER_COUNTER_H

#include "error.h"

#include <stddef.h>

int count_file(const char *input_path, const char *output_path,
               unsigned int k, size_t table_budget, Error *error);

#endif
