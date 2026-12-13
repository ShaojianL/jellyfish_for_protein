#include "counter.h"

#include "fasta.h"
#include "kmer.h"
#include "results.h"
#include "table.h"

#include <dirent.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

typedef struct {
    Table table;
    KmerWindow window;
    char *directory;
    uint64_t runs;
} Counter;

static char *run_path(const Counter *counter, uint64_t generation, uint64_t index,
                      Error *error)
{
    size_t length = strlen(counter->directory);
    char *path;
    if (length > SIZE_MAX - 64) {
        error_set(error, "temporary path is too long");
        return NULL;
    }
    path = malloc(length + 64);
    if (path == NULL) {
        error_set(error, "cannot allocate temporary path");
        return NULL;
    }
    snprintf(path, length + 64, "%s/%" PRIu64 "-%" PRIu64,
             counter->directory, generation, index);
    return path;
}

static int create_directory(Counter *counter, Error *error)
{
    const char *root = getenv("TMPDIR");
    size_t length;
    if (root == NULL || *root == '\0')
        root = "/tmp";
    length = strlen(root);
    if (length > SIZE_MAX - sizeof("/protein-kmer-XXXXXX"))
        return error_set(error, "temporary directory path is too long");
    counter->directory = malloc(length + sizeof("/protein-kmer-XXXXXX"));
    if (counter->directory == NULL)
        return error_set(error, "cannot allocate temporary directory path");
    sprintf(counter->directory, "%s/protein-kmer-XXXXXX", root);
    if (mkdtemp(counter->directory) == NULL) {
        int saved = errno;
        free(counter->directory);
        counter->directory = NULL;
        return error_set(error, "cannot create temporary directory in '%s': %s",
                         root, strerror(saved));
    }
    return 0;
}

static int close_file(FILE *file, const char *description, int status, Error *error)
{
    if (fclose(file) != 0 && status == 0)
        return error_set(error, "cannot close %s: %s", description, strerror(errno));
    return status;
}

static int spill_table(Counter *counter, Error *error)
{
    char *path;
    FILE *file;
    size_t i;
    int status = 0;

    if (counter->table.used == 0)
        return 0;
    if (counter->runs == UINT64_MAX)
        return error_set(error, "too many temporary files");
    if (counter->directory == NULL && create_directory(counter, error) != 0)
        return -1;
    path = run_path(counter, 0, counter->runs, error);
    if (path == NULL)
        return -1;
    file = fopen(path, "wb");
    if (file == NULL) {
        status = error_set(error, "cannot create temporary file '%s': %s",
                           path, strerror(errno));
        free(path);
        return status;
    }
    free(path);
    table_sort(&counter->table);
    for (i = 0; i < counter->table.used; ++i) {
        if (record_write(file, counter->table.entries[i], error) != 0) {
            status = -1;
            break;
        }
    }
    status = close_file(file, "temporary file", status, error);
    if (status != 0)
        return -1;
    ++counter->runs;
    table_clear(&counter->table);
    return 0;
}

static int consume_residue(int character, void *context, Error *error)
{
    Counter *counter = context;
    uint64_t key;
    int group, status;
    if (character == -1 || (group = amino_group(character)) < 0) {
        kmer_reset(&counter->window);
        return 0;
    }
    if (!kmer_push(&counter->window, (unsigned int)group, &key))
        return 0;
    status = table_increment(&counter->table, key, error);
    if (status != 1)
        return status;
    if (spill_table(counter, error) != 0)
        return -1;
    return table_increment(&counter->table, key, error);
}

static int merge_files(const char *left_path, const char *right_path,
                       const char *output_path, Error *error)
{
    FILE *left = NULL, *right = NULL, *output = NULL;
    Entry a, b;
    int have_a, have_b, status = -1;

    left = fopen(left_path, "rb");
    if (left == NULL) {
        error_set(error, "cannot open temporary file '%s': %s", left_path, strerror(errno));
        goto done;
    }
    right = fopen(right_path, "rb");
    if (right == NULL) {
        error_set(error, "cannot open temporary file '%s': %s", right_path, strerror(errno));
        goto done;
    }
    output = fopen(output_path, "wb");
    if (output == NULL) {
        error_set(error, "cannot create temporary file '%s': %s", output_path, strerror(errno));
        goto done;
    }
    have_a = record_read(left, &a, error);
    if (have_a < 0)
        goto done;
    have_b = record_read(right, &b, error);
    if (have_b < 0)
        goto done;
    while (have_a || have_b) {
        Entry next;
        if (!have_b || (have_a && a.key < b.key)) {
            next = a;
            have_a = record_read(left, &a, error);
        } else if (!have_a || b.key < a.key) {
            next = b;
            have_b = record_read(right, &b, error);
        } else {
            if (UINT64_MAX - a.count < b.count) {
                error_set(error, "k-mer count overflow while merging");
                goto done;
            }
            next = a;
            next.count += b.count;
            have_a = record_read(left, &a, error);
            if (have_a < 0)
                goto done;
            have_b = record_read(right, &b, error);
        }
        if (have_a < 0 || have_b < 0 || record_write(output, next, error) != 0)
            goto done;
    }
    status = 0;
done:
    if (output != NULL)
        status = close_file(output, "merged temporary file", status, error);
    if (right != NULL)
        status = close_file(right, "temporary file", status, error);
    if (left != NULL)
        status = close_file(left, "temporary file", status, error);
    return status;
}

static int merge_runs(Counter *counter, Error *error)
{
    uint64_t generation = 0, count = counter->runs;
    while (count > 1) {
        uint64_t pair, next_count = count / 2 + count % 2;
        for (pair = 0; pair < next_count; ++pair) {
            uint64_t index = pair * 2;
            char *left = run_path(counter, generation, index, error);
            char *right = NULL, *output = NULL;
            int status = -1;
            if (left == NULL)
                return -1;
            output = run_path(counter, generation + 1, pair, error);
            if (output == NULL)
                goto pair_done;
            if (index + 1 == count) {
                if (rename(left, output) != 0)
                    error_set(error, "cannot move temporary file: %s", strerror(errno));
                else
                    status = 0;
                goto pair_done;
            }
            right = run_path(counter, generation, index + 1, error);
            if (right == NULL)
                goto pair_done;
            if (merge_files(left, right, output, error) != 0)
                goto pair_done;
            if (unlink(left) != 0 || unlink(right) != 0) {
                error_set(error, "cannot remove merged temporary file: %s", strerror(errno));
                goto pair_done;
            }
            status = 0;
pair_done:
            free(left);
            free(right);
            free(output);
            if (status != 0)
                return -1;
        }
        count = next_count;
        ++generation;
    }
    /* Put the final run at a predictable path for the output writer. */
    if (generation != 0) {
        char *final = run_path(counter, generation, 0, error);
        char *first = run_path(counter, 0, 0, error);
        int status = 0;
        if (final == NULL || first == NULL)
            status = -1;
        else if (rename(final, first) != 0)
            status = error_set(error, "cannot move final temporary file: %s", strerror(errno));
        free(final);
        free(first);
        if (status != 0)
            return -1;
    }
    return 0;
}

static int write_output(Counter *counter, const char *output_path, unsigned int k,
                        Error *error)
{
    size_t length = strlen(output_path);
    char *temporary;
    FILE *output = NULL, *run = NULL;
    int descriptor, status = -1;
    size_t i;
    if (length > SIZE_MAX - sizeof(".tmp.XXXXXX"))
        return error_set(error, "output path is too long");
    temporary = malloc(length + sizeof(".tmp.XXXXXX"));
    if (temporary == NULL)
        return error_set(error, "cannot allocate output path");
    sprintf(temporary, "%s.tmp.XXXXXX", output_path);
    descriptor = mkstemp(temporary);
    if (descriptor < 0) {
        error_set(error, "cannot create output near '%s': %s", output_path, strerror(errno));
        free(temporary);
        return -1;
    }
    output = fdopen(descriptor, "wb");
    if (output == NULL) {
        int saved = errno;
        close(descriptor);
        error_set(error, "cannot open output stream: %s", strerror(saved));
        goto done;
    }
    if (result_write_header(output, k, error) != 0)
        goto done;
    if (counter->runs != 0) {
        Entry entry;
        int read_status;
        char *path = run_path(counter, 0, 0, error);
        if (path == NULL)
            goto done;
        run = fopen(path, "rb");
        if (run == NULL)
            error_set(error, "cannot open final temporary file: %s", strerror(errno));
        free(path);
        if (run == NULL)
            goto done;
        while ((read_status = record_read(run, &entry, error)) == 1) {
            if (record_write(output, entry, error) != 0)
                goto done;
        }
        if (read_status < 0)
            goto done;
    } else {
        table_sort(&counter->table);
        for (i = 0; i < counter->table.used; ++i) {
            if (record_write(output, counter->table.entries[i], error) != 0)
                goto done;
        }
    }
    status = 0;
done:
    if (run != NULL)
        status = close_file(run, "final temporary file", status, error);
    if (output != NULL)
        status = close_file(output, "results file", status, error);
    if (status == 0 && rename(temporary, output_path) != 0)
        status = error_set(error, "cannot install results '%s': %s",
                           output_path, strerror(errno));
    if (status != 0 && unlink(temporary) != 0 && errno != ENOENT)
        fprintf(stderr, "cannot remove temporary output '%s': %s\n", temporary, strerror(errno));
    free(temporary);
    return status;
}

static int cleanup_directory(Counter *counter, Error *error)
{
    DIR *directory;
    struct dirent *entry;
    int status = 0;
    if (counter->directory == NULL)
        return 0;
    directory = opendir(counter->directory);
    if (directory == NULL)
        return error_set(error, "cannot open temporary directory '%s': %s",
                         counter->directory, strerror(errno));
    errno = 0;
    while ((entry = readdir(directory)) != NULL) {
        size_t length;
        char *path;
        if (strcmp(entry->d_name, ".") == 0 || strcmp(entry->d_name, "..") == 0)
            continue;
        length = strlen(counter->directory) + strlen(entry->d_name) + 2;
        path = malloc(length);
        if (path == NULL) {
            status = error_set(error, "cannot allocate cleanup path");
            break;
        }
        snprintf(path, length, "%s/%s", counter->directory, entry->d_name);
        if (unlink(path) != 0 && status == 0)
            status = error_set(error, "cannot remove temporary file '%s': %s",
                               path, strerror(errno));
        free(path);
        errno = 0;
    }
    if (errno != 0 && status == 0)
        status = error_set(error, "cannot read temporary directory: %s", strerror(errno));
    if (closedir(directory) != 0 && status == 0)
        status = error_set(error, "cannot close temporary directory: %s", strerror(errno));
    if (rmdir(counter->directory) != 0) {
        if (status == 0)
            status = error_set(error, "cannot remove temporary directory '%s': %s",
                               counter->directory, strerror(errno));
    }
    return status;
}

int count_file(const char *input_path, const char *output_path,
               unsigned int k, size_t table_budget, Error *error)
{
    Counter counter = {0};
    FILE *input = NULL;
    struct stat input_info, output_info;
    int status = -1;
    Error cleanup_error = {{0}};

    input = fopen(input_path, "rb");
    if (input == NULL)
        return error_set(error, "cannot open FASTA '%s': %s", input_path, strerror(errno));
    if (fstat(fileno(input), &input_info) != 0) {
        error_set(error, "cannot inspect FASTA: %s", strerror(errno));
        goto done;
    }
    if (stat(output_path, &output_info) == 0) {
        if (input_info.st_dev == output_info.st_dev &&
            input_info.st_ino == output_info.st_ino) {
            error_set(error, "input and output refer to the same file");
            goto done;
        }
    } else if (errno != ENOENT) {
        error_set(error, "cannot inspect output '%s': %s", output_path, strerror(errno));
        goto done;
    }
    if (table_init(&counter.table, table_budget, error) != 0)
        goto done;
    kmer_init(&counter.window, k);
    if (fasta_read(input, consume_residue, &counter, error) != 0)
        goto done;
    if (counter.runs != 0 &&
        (spill_table(&counter, error) != 0 || merge_runs(&counter, error) != 0))
        goto done;
    if (write_output(&counter, output_path, k, error) != 0)
        goto done;
    status = 0;
done:
    if (input != NULL)
        status = close_file(input, "FASTA input", status, error);
    if (cleanup_directory(&counter, &cleanup_error) != 0) {
        if (status == 0) {
            *error = cleanup_error;
            status = -1;
        } else {
            fprintf(stderr, "cleanup: %s\n", cleanup_error.message);
        }
    }
    free(counter.directory);
    table_destroy(&counter.table);
    return status;
}
