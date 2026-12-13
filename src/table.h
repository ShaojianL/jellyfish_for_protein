#ifndef PROTEIN_KMER_TABLE_H
#define PROTEIN_KMER_TABLE_H

#include "error.h"

#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint64_t key;
    uint64_t count;
} Entry;

typedef struct {
    Entry *entries;
    size_t capacity;
    size_t used;
    size_t budget;
} Table;

int table_init(Table *table, size_t budget, Error *error);
void table_destroy(Table *table);
/* Returns 1 if a new entry cannot fit and the table must be spilled. */
int table_increment(Table *table, uint64_t key, Error *error);
void table_sort(Table *table);
void table_clear(Table *table);

#endif
