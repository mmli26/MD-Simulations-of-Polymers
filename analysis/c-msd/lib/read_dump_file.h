#ifndef READ_DUMP_FILE_H
#define READ_DUMP_FILE_H

#include <stdio.h> // Good practice to include standard libs here

/*
 * Gets the number of atoms from a LAMMPS dump file.
 * Returns -1 on error.
 */
int get_natom_from_dump(const char *filename);

/*
 * Reads atom data from a LAMMPS dump file into pre-allocated arrays.
 */
void read_dump_data(const char *filename, int nAtom, float *rr, float *wrr, int *atype);

#endif // READ_DUMP_FILE_H
