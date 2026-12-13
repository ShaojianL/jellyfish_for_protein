#include "counter.h"
#include "error.h"
#include "kmer.h"
#include "results.h"

#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void usage(FILE *output)
{
    fprintf(output,
            "Usage:\n"
            "  protein-kmer count -k LENGTH -o RESULTS [-m BYTES] INPUT.fasta\n"
            "  protein-kmer dump RESULTS\n"
            "\n"
            "  -k LENGTH  k-mer length, from 1 to %d\n"
            "  -o RESULTS binary results path\n"
            "  -m BYTES   hash-table memory budget (default: 67108864)\n",
            MAX_K);
}

static int parse_number(const char *text, uintmax_t maximum, uintmax_t *value)
{
    char *end;
    uintmax_t parsed;
    const char *character;
    if (*text == '\0')
        return -1;
    for (character = text; *character != '\0'; ++character) {
        if (*character < '0' || *character > '9')
            return -1;
    }
    errno = 0;
    parsed = strtoumax(text, &end, 10);
    if (errno == ERANGE || *end != '\0' || parsed == 0 || parsed > maximum)
        return -1;
    *value = parsed;
    return 0;
}

static int run_count(int argc, char **argv, Error *error)
{
    unsigned int k = 0;
    size_t budget = 64 * 1024 * 1024;
    const char *output = NULL;
    uintmax_t number;
    int option;

    opterr = 0;
    optind = 1;
    while ((option = getopt(argc, argv, "k:o:m:")) != -1) {
        switch (option) {
        case 'k':
            if (parse_number(optarg, MAX_K, &number) != 0)
                return error_set(error, "k-mer length must be between 1 and %d", MAX_K);
            k = (unsigned int)number;
            break;
        case 'o':
            output = optarg;
            break;
        case 'm':
            if (parse_number(optarg, SIZE_MAX, &number) != 0)
                return error_set(error, "invalid hash-table memory budget");
            budget = (size_t)number;
            break;
        default:
            return error_set(error, "unknown option or missing option argument");
        }
    }
    if (k == 0 || output == NULL || optind != argc - 1)
        return error_set(error, "count requires -k, -o, and one FASTA input");
    return count_file(argv[optind], output, k, budget, error);
}

int main(int argc, char **argv)
{
    Error error = {{0}};
    int status;
    if (argc == 2 && (strcmp(argv[1], "--help") == 0 ||
                      strcmp(argv[1], "-h") == 0)) {
        usage(stdout);
        return 0;
    }
    if (argc < 2) {
        usage(stderr);
        return 2;
    }
    if (strcmp(argv[1], "count") == 0) {
        status = run_count(argc - 1, argv + 1, &error);
    } else if (strcmp(argv[1], "dump") == 0) {
        if (argc != 3)
            status = error_set(&error, "dump requires one results file");
        else
            status = result_dump(argv[2], stdout, &error);
    } else {
        status = error_set(&error, "unknown command '%s'", argv[1]);
    }
    if (status != 0) {
        fprintf(stderr, "protein-kmer: %s\n", error.message);
        return 1;
    }
    return 0;
}
