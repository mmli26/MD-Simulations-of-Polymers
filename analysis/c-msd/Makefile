# Build the MPI mean-squared-displacement analyzer (needs an MPI C compiler).
CC      ?= mpicc
CFLAGS  ?= -O3
LDLIBS  = -lm

msd_analyzer: msd.c lib/read_dump_file.c lib/read_dump_file.h
	$(CC) $(CFLAGS) -o $@ msd.c lib/read_dump_file.c $(LDLIBS)

clean:
	rm -f msd_analyzer *.o lib/*.o

.PHONY: clean
