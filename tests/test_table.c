#include "table.h"

#include <assert.h>
#include <stdint.h>
#include <string.h>

int main(void)
{
    Error error = {{0}};
    Table table;
    size_t i;

    assert(table_init(&table, 256, &error) == 0);
    assert(table_increment(&table, 42, &error) == 0);
    for (i = 0; i < table.capacity; ++i) {
        if (table.entries[i].count != 0) {
            table.entries[i].count = UINT64_MAX;
            break;
        }
    }
    assert(i < table.capacity);
    assert(table_increment(&table, 42, &error) == -1);
    assert(strstr(error.message, "overflow") != NULL);
    assert(table.entries[i].count == UINT64_MAX);
    table_destroy(&table);
    return 0;
}
