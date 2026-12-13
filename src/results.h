#ifndef PROTEIN_KMER_RESULTS_H
#define PROTEIN_KMER_RESULTS_H

#include "error.h"
#include "table.h"

#include <stdio.h>

int result_write_header(FILE *file, unsigned int k, Error *error);
int result_read_header(FILE *file, unsigned int *k, Error *error);
int record_write(FILE *file, Entry entry, Error *error);
/* Returns 1 for a record, 0 at clean EOF, and -1 for an error. */
int record_read(FILE *file, Entry *entry, Error *error);
int result_dump(const char *path, FILE *output, Error *error);

#endif
