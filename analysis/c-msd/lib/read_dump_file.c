#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include "read_dump_file.h"

#define NCOL 8

int get_natom_from_dump(const char *filename) {
    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        return -1; // Indicate error
    }

    char buffer[256];
    int nAtom = -1;
    while (fgets(buffer, sizeof(buffer), fp) != NULL) {
        if (strstr(buffer, "ITEM: NUMBER OF ATOMS")) {
            if (fgets(buffer, sizeof(buffer), fp) != NULL) {
                nAtom = atoi(buffer);
                break;
            }
        }
    }
    fclose(fp);
    return nAtom;
}

void read_dump_data(const char *filename, int nAtom, float *rr, float *wrr, int *atype) {
    FILE *fp = fopen(filename, "r");
    if (fp == NULL) {
        fprintf(stderr, "Error: Could not open file %s\n", filename);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    char buffer[512];
    int found = 0;
    while (fgets(buffer, sizeof(buffer), fp) != NULL) {
        if (strstr(buffer, "ITEM: ATOMS")) {
            found = 1;
            break; // Found the data section
        }
    }
    if (!found) {
        fprintf(stderr, "Error: No 'ITEM: ATOMS' section in %s\n", filename);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    /* Map column names from the header, e.g. "ITEM: ATOMS id mol type x y z xu yu zu".
       col[] holds the column index of: id, type, x, y, z, xu, yu, zu. */
    const char *names[NCOL] = {"id", "type", "x", "y", "z", "xu", "yu", "zu"};
    int col[NCOL];
    for (int c = 0; c < NCOL; c++) col[c] = -1;
    int nColumns = 0;
    char *tok = strtok(buffer + strlen("ITEM: ATOMS"), " \t\r\n");
    while (tok != NULL) {
        for (int c = 0; c < NCOL; c++) {
            if (strcmp(tok, names[c]) == 0) col[c] = nColumns;
        }
        nColumns++;
        tok = strtok(NULL, " \t\r\n");
    }
    for (int c = 0; c < NCOL; c++) {
        if (col[c] < 0) {
            fprintf(stderr, "Error: Column '%s' missing from %s\n", names[c], filename);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    /* Dumps written by many MPI ranks are not sorted, so every atom is
       stored at index (id - 1). */
    double value[NCOL];
    for (int i = 0; i < nAtom; ++i) {
        if (fgets(buffer, sizeof(buffer), fp) == NULL) {
             fprintf(stderr, "Error: File %s ended unexpectedly.\n", filename);
             MPI_Abort(MPI_COMM_WORLD, 1);
        }
        int column = 0, seen = 0;
        for (tok = strtok(buffer, " \t\r\n"); tok != NULL; tok = strtok(NULL, " \t\r\n"), column++) {
            for (int c = 0; c < NCOL; c++) {
                if (col[c] == column) { value[c] = atof(tok); seen++; }
            }
        }
        int id = (int)value[0];
        if (seen != NCOL || id < 1 || id > nAtom) {
            fprintf(stderr, "Error: Malformed atom line %d in %s\n", i + 1, filename);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        int k = id - 1;
        atype[k] = (int)value[1];
        for (int d = 0; d < 3; d++) {
            wrr[k * 3 + d] = (float)value[2 + d];
            rr[k * 3 + d] = (float)value[5 + d];
        }
    }
    fclose(fp);
}
