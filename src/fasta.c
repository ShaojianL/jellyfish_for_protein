#include "fasta.h"

#include <ctype.h>

int fasta_read(FILE *input, FastaEvent event, void *context, Error *error)
{
    int ch, at_line_start = 1, in_header = 0, header_text = 0;
    int saw_header = 0;
    unsigned long long line = 1;

    while ((ch = fgetc(input)) != EOF) {
        if (ch == '\n') {
            if (in_header && !header_text)
                return error_set(error, "empty FASTA header at line %llu", line);
            in_header = 0;
            at_line_start = 1;
            ++line;
            continue;
        }
        if (in_header) {
            if (!isspace((unsigned char)ch))
                header_text = 1;
            continue;
        }
        if (at_line_start && ch == '>') {
            saw_header = 1;
            in_header = 1;
            header_text = 0;
            at_line_start = 0;
            if (event(-1, context, error) != 0)
                return -1;
            continue;
        }
        at_line_start = 0;
        if (ch == '\r' || ch == ' ' || ch == '\t')
            continue;
        if (!saw_header)
            return error_set(error, "sequence before FASTA header at line %llu", line);
        if (!((ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z') ||
              ch == '*' || ch == '-'))
            return error_set(error, "invalid FASTA character at line %llu", line);
        if (event(ch, context, error) != 0)
            return -1;
    }
    if (ferror(input))
        return error_set(error, "error reading FASTA input");
    if (!saw_header)
        return error_set(error, "FASTA input has no records");
    if (in_header && !header_text)
        return error_set(error, "empty FASTA header at line %llu", line);
    return 0;
}
