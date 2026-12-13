#include "table.h"

#include <stdlib.h>
#include <string.h>

static size_t index_for(uint64_t key, size_t capacity)
{
    key ^= key >> 30;
    key *= UINT64_C(0xbf58476d1ce4e5b9);
    key ^= key >> 27;
    key *= UINT64_C(0x94d049bb133111eb);
    key ^= key >> 31;
    return (size_t)key & (capacity - 1);
}

static Entry *find_entry(Entry *entries, size_t capacity, uint64_t key)
{
    size_t index = index_for(key, capacity);
    while (entries[index].count != 0 && entries[index].key != key)
        index = (index + 1) & (capacity - 1);
    return &entries[index];
}

int table_init(Table *table, size_t budget, Error *error)
{
    size_t capacity = 16;
    memset(table, 0, sizeof(*table));
    if (budget < capacity * sizeof(Entry))
        return error_set(error, "hash-table budget must be at least %zu bytes",
                         capacity * sizeof(Entry));
    table->entries = calloc(capacity, sizeof(Entry));
    if (table->entries == NULL)
        return error_set(error, "cannot allocate hash table");
    table->capacity = capacity;
    table->budget = budget;
    return 0;
}

void table_destroy(Table *table)
{
    free(table->entries);
    memset(table, 0, sizeof(*table));
}

static int table_grow(Table *table, Error *error)
{
    size_t old_capacity = table->capacity;
    size_t new_capacity, i;
    Entry *grown;

    /* Both allocations coexist during rehashing and count against the budget. */
    if (old_capacity > SIZE_MAX / 2)
        return 1;
    new_capacity = old_capacity * 2;
    if (new_capacity > table->budget / sizeof(Entry) ||
        old_capacity > table->budget / sizeof(Entry) - new_capacity)
        return 1;
    grown = calloc(new_capacity, sizeof(Entry));
    if (grown == NULL)
        return error_set(error, "cannot grow hash table");
    for (i = 0; i < old_capacity; ++i) {
        Entry entry = table->entries[i];
        if (entry.count != 0)
            *find_entry(grown, new_capacity, entry.key) = entry;
    }
    free(table->entries);
    table->entries = grown;
    table->capacity = new_capacity;
    return 0;
}

int table_increment(Table *table, uint64_t key, Error *error)
{
    Entry *entry = find_entry(table->entries, table->capacity, key);
    if (entry->count != 0) {
        if (entry->count == UINT64_MAX)
            return error_set(error, "k-mer count overflow");
        ++entry->count;
        return 0;
    }
    if (table->used >= table->capacity / 2) {
        int status = table_grow(table, error);
        if (status != 0)
            return status;
        entry = find_entry(table->entries, table->capacity, key);
    }
    entry->key = key;
    entry->count = 1;
    ++table->used;
    return 0;
}

static int entry_compare(const void *left, const void *right)
{
    const Entry *a = left, *b = right;
    if (a->count == 0 || b->count == 0)
        return (a->count == 0) - (b->count == 0);
    return (a->key > b->key) - (a->key < b->key);
}

void table_sort(Table *table)
{
    qsort(table->entries, table->capacity, sizeof(Entry), entry_compare);
}

void table_clear(Table *table)
{
    memset(table->entries, 0, table->capacity * sizeof(Entry));
    table->used = 0;
}
