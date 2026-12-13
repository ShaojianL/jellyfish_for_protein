CC ?= cc
CPPFLAGS += -D_POSIX_C_SOURCE=200809L -D_DARWIN_C_SOURCE -Isrc
CFLAGS ?= -O2
CFLAGS += -std=c11 -Wall -Wextra -Wpedantic

SOURCES = src/main.c src/error.c src/fasta.c src/kmer.c src/table.c \
	src/results.c src/counter.c
OBJECTS = $(SOURCES:.c=.o)

.PHONY: all clean test

all: protein-kmer

protein-kmer: $(OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

src/%.o: src/%.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

tests/test_table: tests/test_table.c src/table.c src/error.c src/table.h src/error.h
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ tests/test_table.c src/table.c src/error.c $(LDLIBS)

test: protein-kmer tests/test_table
	./tests/test_table
	python3 -m unittest discover -s tests -v

clean:
	rm -f protein-kmer $(OBJECTS) $(OBJECTS:.o=.d) tests/test_table

-include $(OBJECTS:.o=.d)
