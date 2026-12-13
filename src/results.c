#include "results.h"

#include "kmer.h"

#include <errno.h>
#include <inttypes.h>
#include <string.h>

static void put_u64(unsigned char *buffer, uint64_t value)
{
    unsigned int i;
    for (i = 0; i < 8; ++i) {
        buffer[i] = (unsigned char)(value & 0xff);
        value >>= 8;
    }
}

static uint64_t get_u64(const unsigned char *buffer)
{
    uint64_t value = 0;
    unsigned int i;
    for (i = 8; i > 0; --i)
        value = (value << 8) | buffer[i - 1];
    return value;
}

int result_write_header(FILE *file, unsigned int k, Error *error)
{
    unsigned char header[32] = { 'P', 'K', 'M', 'E', 'R', '\r', '\n', 0,
                                 1, (unsigned char)k };
    memcpy(header + 10, amino_groups, AMINO_ACID_COUNT);
    if (fwrite(header, 1, sizeof(header), file) != sizeof(header))
        return error_set(error, "cannot write results header: %s", strerror(errno));
    return 0;
}

int result_read_header(FILE *file, unsigned int *k, Error *error)
{
    unsigned char header[32];
    static const unsigned char magic[8] = { 'P', 'K', 'M', 'E', 'R', '\r', '\n', 0 };
    if (fread(header, 1, sizeof(header), file) != sizeof(header))
        return error_set(error, "incomplete results header");
    if (memcmp(header, magic, sizeof(magic)) != 0 || header[8] != 1 ||
        header[9] == 0 || header[9] > MAX_K ||
        memcmp(header + 10, amino_groups, AMINO_ACID_COUNT) != 0 ||
        header[30] != 0 || header[31] != 0)
        return error_set(error, "unsupported or invalid results header");
    *k = header[9];
    return 0;
}

int record_write(FILE *file, Entry entry, Error *error)
{
    unsigned char buffer[16];
    put_u64(buffer, entry.key);
    put_u64(buffer + 8, entry.count);
    if (fwrite(buffer, 1, sizeof(buffer), file) != sizeof(buffer))
        return error_set(error, "cannot write k-mer record: %s", strerror(errno));
    return 0;
}

int record_read(FILE *file, Entry *entry, Error *error)
{
    unsigned char buffer[16];
    size_t read_count = fread(buffer, 1, sizeof(buffer), file);
    if (read_count == 0 && feof(file) && !ferror(file))
        return 0;
    if (read_count != sizeof(buffer)) {
        if (ferror(file))
            return error_set(error, "cannot read k-mer record: %s", strerror(errno));
        return error_set(error, "truncated k-mer record");
    }
    entry->key = get_u64(buffer);
    entry->count = get_u64(buffer + 8);
    if (entry->count == 0)
        return error_set(error, "invalid zero-count k-mer record");
    return 1;
}

int result_dump(const char *path, FILE *output, Error *error)
{
    FILE *input = fopen(path, "rb");
    unsigned int k;
    uint64_t previous = 0;
    int status = -1, read_status, first = 1;
    Entry entry;
    char text[MAX_K + 1];

    if (input == NULL)
        return error_set(error, "cannot open results '%s': %s", path, strerror(errno));
    if (result_read_header(input, &k, error) != 0)
        goto done;
    while ((read_status = record_read(input, &entry, error)) == 1) {
        if (entry.key >= (UINT64_C(1) << (3 * k)) ||
            (!first && entry.key <= previous)) {
            error_set(error, "invalid or unsorted k-mer record");
            goto done;
        }
        first = 0;
        previous = entry.key;
        kmer_string(entry.key, k, text);
        if (fprintf(output, "%s\t%" PRIu64 "\n", text, entry.count) < 0) {
            error_set(error, "cannot write text output: %s", strerror(errno));
            goto done;
        }
    }
    if (read_status < 0)
        goto done;
    if (fflush(output) != 0) {
        error_set(error, "cannot flush text output: %s", strerror(errno));
        goto done;
    }
    status = 0;
done:
    if (fclose(input) != 0 && status == 0)
        status = error_set(error, "cannot close results: %s", strerror(errno));
    return status;
}
