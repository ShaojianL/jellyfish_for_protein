#ifndef PROTEIN_KMER_FASTA_H
#define PROTEIN_KMER_FASTA_H

#include "error.h"

#include <stdio.h>

typedef int (*FastaEvent)(int character, void *context, Error *error);

/* A character of -1 marks a record boundary. */
int fasta_read(FILE *input, FastaEvent event, void *context, Error *error);

#endif
