#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <mpi.h>
#include "lib/read_dump_file.h"

// Helper function to check if a file exists
int fileExists(const char *filename) {
    FILE *file = fopen(filename, "r");
    if (file) {
        fclose(file);
        return 1; // True, file exists
    }
    return 0; // False, file does not exist
}

int main(int argc, char** argv) {
    // MPI setup
    int me = 0, nprocs = 1;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    double start_time;
    if (me == 0) {
        start_time = MPI_Wtime();
    }

    // Input Variables
    int dumpStep = 0, endStep = 0, breakStep = 0, initStep = 0;
    float dt = 0.0;
    int nTypes = 0;
    int *types = NULL;
    char directory[256] = {0};

    // Derived Variables
    int nStep, nBreak;
    int nAtom = 0;

    char buffer0[512], buffer1[512], TempC[30];

    // Rank 0 reads input and broadcasts it
    if (me == 0) {
        printf("# Reading input parameters...\n");
        while (fgets(buffer0, sizeof(buffer0) - 1, stdin) != NULL) {
             if (strstr(buffer0, "dumpStep")) sscanf(buffer0, "%s %i", TempC, &dumpStep);
             else if (strstr(buffer0, "endStep")) sscanf(buffer0, "%s %i", TempC, &endStep);
             else if (strstr(buffer0, "breakStep")) sscanf(buffer0, "%s %i", TempC, &breakStep);
             else if (strstr(buffer0, "initStep")) sscanf(buffer0, "%s %i", TempC, &initStep);
             else if (strstr(buffer0, "dt")) sscanf(buffer0, "%s %f", TempC, &dt);
             else if (strstr(buffer0, "directory")) sscanf(buffer0, "%s %s", TempC, directory);
             else if (strstr(buffer0, "nTypes")) {
                 sscanf(buffer0, "%s %i", TempC, &nTypes);
                 types = (int *)malloc(nTypes * sizeof(int));
             } else if (strstr(buffer0, "types") && types != NULL) {
                 char *token = strtok(buffer0, " \t\n");
                 for (int i = 0; i < nTypes; i++) {
                     token = strtok(NULL, " \t\n");
                     if (token != NULL) types[i] = atoi(token);
                 }
             }
        }
        printf("# Input reading complete.\n");

        nStep = (endStep - initStep) / dumpStep + 1;
        nBreak = (breakStep - initStep) / dumpStep + 1;

        sprintf(buffer0, "%sdump.%09i.txt", directory, initStep);
        nAtom = get_natom_from_dump(buffer0);
        if (nAtom <= 0) {
            fprintf(stderr, "FATAL: Could not get atom count from initial file: %s. Exiting.\n", buffer0);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        printf("# Found %i atoms.\n", nAtom);
    }

    // Broadcast data
    MPI_Bcast(&dumpStep, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&initStep, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nStep, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nBreak, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&dt, 1, MPI_FLOAT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nAtom, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&nTypes, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(directory, 256, MPI_CHAR, 0, MPI_COMM_WORLD);

    if (me != 0) {
        types = (int *)malloc(nTypes * sizeof(int));
    }
    MPI_Bcast(types, nTypes, MPI_INT, 0, MPI_COMM_WORLD);

    double *msd_local = (double *)calloc(nBreak, sizeof(double));
    double *n_msd_local = (double *)calloc(nBreak, sizeof(double));
    
    // Main Calculation Loop
    long long total_pairs = 0;
    for (int i = 1; i < nBreak; i++) {
        for (int j = 0; j < nStep - i; j++) {
            if (total_pairs % nprocs == me) {
                sprintf(buffer0, "%sdump.%09i.txt", directory, initStep + j * dumpStep);
                sprintf(buffer1, "%sdump.%09i.txt", directory, initStep + (j + i) * dumpStep);

                if (fileExists(buffer0) && fileExists(buffer1)) {
                    float *rr0 = (float *)malloc(nAtom * 3 * sizeof(float));
                    float *wrr0 = (float *)malloc(nAtom * 3 * sizeof(float));
                    float *rr1 = (float *)malloc(nAtom * 3 * sizeof(float));
                    float *wrr1 = (float *)malloc(nAtom * 3 * sizeof(float));
                    int *atype = (int *)malloc(nAtom * sizeof(int));

                    if (!rr0 || !wrr0 || !rr1 || !wrr1 || !atype) {
                        fprintf(stderr, "Rank %d: Malloc failed!\n", me);
                        MPI_Abort(MPI_COMM_WORLD, 1);
                    }

                    read_dump_data(buffer0, nAtom, rr0, wrr0, atype);
                    read_dump_data(buffer1, nAtom, rr1, wrr1, atype);

                    for (int at_idx = 0; at_idx < nAtom; at_idx++) {
                        for (int type_idx = 0; type_idx < nTypes; type_idx++) {
                            if (atype[at_idx] == types[type_idx]) {
                                float dr2 = 0.0;
                                for (int dim = 0; dim < 3; dim++) {
                                    float dr = rr0[at_idx * 3 + dim] - rr1[at_idx * 3 + dim];
                                    dr2 += dr * dr;
                                }
                                msd_local[i] += dr2;
                                n_msd_local[i]++;
                            }
                        }
                    }
                    
                    free(rr0); free(wrr0); free(rr1); free(wrr1); free(atype);

                } else {
                    fprintf(stderr, "Rank %d Warning: Skipping pair due to missing file(s).\n", me);
                }
            }
            
            total_pairs++;
        }
    }

    // Reduce results to Process 0
    double *msd_global = NULL;
    double *n_msd_global = NULL;
    if (me == 0) {
        msd_global = (double *)calloc(nBreak, sizeof(double));
        n_msd_global = (double *)calloc(nBreak, sizeof(double));
    }
    
    MPI_Reduce(msd_local, msd_global, nBreak, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(n_msd_local, n_msd_global, nBreak, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    // Print Final Output from Process 0
    if (me == 0) {
        printf("# Calculation finished. Writing output to msd.txt...\n");
        FILE *fpw0 = fopen("msd.txt", "w");
        if (fpw0 == NULL) {
            perror("Failed to open output file msd.txt");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        
        fprintf(fpw0, "# t (LJ time units)  MSD (sigma^2)\n");
        fprintf(fpw0, "0.0 0.0\n");
        for (int i = 1; i < nBreak; i++) {
            if (n_msd_global[i] > 0) {
                double final_msd = msd_global[i] / n_msd_global[i];
                double time_val = (double)i * dumpStep * dt;
                fprintf(fpw0, "%f %f\n", time_val, final_msd);
            }
        }
        fclose(fpw0);
        printf("# Done writing output.\n");

        double end_time = MPI_Wtime();
        printf("# Total wall clock time: %f seconds\n", end_time - start_time);
        
        free(msd_global);
        free(n_msd_global);
    }

    // Finalize
    free(types);
    free(msd_local);
    free(n_msd_local);
    MPI_Finalize();
    return 0;
}
