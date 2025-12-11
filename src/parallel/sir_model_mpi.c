#define _POSIX_C_SOURCE 200112L
#define _USE_MATH_DEFINES

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <errno.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif


#define GRID_SIZE 1000
#define DAYS 365

typedef unsigned char State;
enum { S = 0, I = 1, R = 2, D = 3 };

typedef struct {
    double beta, gamma, delta;
    int incubation;
} EpiParams;

static inline size_t gidx(int gi, int gj) { return (size_t)gi * GRID_SIZE + (size_t)gj; }

int main(int argc, char **argv) {
    MPI_Init(&argc, &argv);
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int seed = (argc > 1) ? atoi(argv[1]) : (int)time(NULL);
    unsigned int rnd = (unsigned int)(seed + rank * 7919);

    /* 1D row decomposition: each rank gets rows_per_rank (last rank may get remainder) */
    int base = GRID_SIZE / size;
    int rem = GRID_SIZE % size;
    int local_rows = base + (rank < rem ? 1 : 0);
    int row_offset = rank * base + (rank < rem ? rank : rem);
    int local_cells = local_rows * GRID_SIZE;

    /* allocate local buffers */
    State *local = NULL, *local_next = NULL;
    int *infected_at = NULL;
    if (posix_memalign((void**)&local, 64, (size_t)local_cells * sizeof(State)) != 0) { perror("posix_memalign local"); MPI_Abort(MPI_COMM_WORLD, 1); }
    if (posix_memalign((void**)&local_next, 64, (size_t)local_cells * sizeof(State)) != 0) { perror("posix_memalign next"); MPI_Abort(MPI_COMM_WORLD, 1); }
    if (posix_memalign((void**)&infected_at, 64, (size_t)local_cells * sizeof(int)) != 0) { perror("posix_memalign infected_at"); MPI_Abort(MPI_COMM_WORLD, 1); }

    for (int i = 0; i < local_cells; ++i) { local[i] = S; local_next[i] = S; infected_at[i] = -1; }

    /* initial infected: same rule as sequential - central circle.
       Each rank decides locally if it owns any of those global coords. */
    int initial_infected = 100;
    int center = GRID_SIZE / 2;
    int radius = (int) sqrt(initial_infected / M_PI);
    int placed = 0;

    /* Loop global coordinates over block owned by rank */
    for (int gi = row_offset; gi < row_offset + local_rows; ++gi) {
        for (int gj = 0; gj < GRID_SIZE; ++gj) {
            double d2 = (double)(gi - center) * (gi - center) + (double)(gj - center) * (gj - center);
            if (d2 <= (double)radius * radius && placed < initial_infected) {
                int li = gi - row_offset;
                local[li * GRID_SIZE + gj] = I;
                infected_at[li * GRID_SIZE + gj] = 0;
                placed++;
            }
        }
    }
    /* Note: placed is local; globally number of initial_infected may be >= requested if circle spans multiple ranks.
       That's acceptable (consistent initialization across ranks). */

    EpiParams P = { .beta = 0.3, .gamma = 0.1, .delta = 0.01, .incubation = 14 };

    /* halo rows buffers (top and bottom) */
    State *recv_top = malloc(GRID_SIZE * sizeof(State));
    State *recv_bottom = malloc(GRID_SIZE * sizeof(State));
    State *send_top = malloc(GRID_SIZE * sizeof(State));
    State *send_bottom = malloc(GRID_SIZE * sizeof(State));
    if (!recv_top || !recv_bottom || !send_top || !send_bottom) { perror("malloc halos"); MPI_Abort(MPI_COMM_WORLD, 1); }

    /* Prepare output on root */
    FILE *sf = NULL;
    if (rank == 0) {
        system("mkdir -p results");
        sf = fopen("results/statistics_mpi.csv", "w");
        if (!sf) { perror("fopen stats"); MPI_Abort(MPI_COMM_WORLD, 1); }
        fprintf(sf, "day,S,I,R,D,new_infections,R0\n");
        fflush(sf);
    }

    MPI_Barrier(MPI_COMM_WORLD);
        /* --- BEGIN: tilemap creation (gather partition info & write CSV) --- */
    int info[4];
    info[0] = rank;
    info[1] = row_offset;   /* first global row owned by this rank */
    info[2] = local_rows;   /* number of rows owned by this rank */
    info[3] = GRID_SIZE;    /* number of columns (global) */

    int *all_info = NULL;
    if (rank == 0) {
        all_info = (int*)malloc(size * 4 * sizeof(int));
        if (!all_info) { perror("malloc all_info"); MPI_Abort(MPI_COMM_WORLD, 1); }
    }

    /* gather each rank's partition info to root */
    MPI_Gather(info, 4, MPI_INT, all_info, 4, MPI_INT, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        /* create results directories and write tilemap.csv */
        system("mkdir -p results");
        system("mkdir -p results/tiles");

        FILE *tm = fopen("results/tilemap.csv", "w");
        if (!tm) {
            perror("fopen results/tilemap.csv");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        fprintf(tm, "rank,row_offset,rows,cols\n");
        for (int r = 0; r < size; ++r) {
            int *p = &all_info[r * 4];
            fprintf(tm, "%d,%d,%d,%d,%d\n", p[0], p[1], 0, p[2], p[3]);
        }
        fclose(tm);
        free(all_info);
        /* optional: confirmation print */
        printf("tilemap.csv written (ranks = %d)\n", size);
        fflush(stdout);
    }
    /* --- END: tilemap creation --- */

    double t0 = MPI_Wtime();

    for (int day = 0; day < DAYS; ++day) {
        /* pack top and bottom */
        for (int c = 0; c < GRID_SIZE; ++c) {
            send_top[c] = local[0 * GRID_SIZE + c];
            send_bottom[c] = local[(local_rows - 1) * GRID_SIZE + c];
        }

        int up = (rank == 0) ? size - 1 : rank - 1;
        int down = (rank + 1) % size;

        /* exchange top/bottom with periodic boundary (consistent with original) */
        MPI_Sendrecv(send_top, GRID_SIZE, MPI_UINT8_T, up, 11,
                     recv_bottom, GRID_SIZE, MPI_UINT8_T, down, 11,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        MPI_Sendrecv(send_bottom, GRID_SIZE, MPI_UINT8_T, down, 12,
                     recv_top, GRID_SIZE, MPI_UINT8_T, up, 12,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);

        /* update interior cells: use recv_top/recv_bottom for neighbors outside local block */
        int local_new = 0;
        for (int li = 0; li < local_rows; ++li) {
            for (int j = 0; j < GRID_SIZE; ++j) {
                int idx = li * GRID_SIZE + j;
                State cur = local[idx];

                if (cur == S) {
                    int cnt = 0;
                    /* iterate neighbors (8-neighborhood) */
                    for (int di = -1; di <= 1; ++di) {
                        for (int dj = -1; dj <= 1; ++dj) {
                            if (di == 0 && dj == 0) continue;
                            int ngi = li + di;
                            int ngj = (j + dj + GRID_SIZE) % GRID_SIZE;
                            State nb;
                            if (ngi < 0) nb = recv_top[ngj];
                            else if (ngi >= local_rows) nb = recv_bottom[ngj];
                            else nb = local[ngi * GRID_SIZE + ngj];
                            if (nb == I) cnt++;
                        }
                    }
                    if (cnt > 0) {
                        double Pinf = 1.0 - pow(1.0 - P.beta, cnt);
                        if ((double)rand_r(&rnd) / RAND_MAX < Pinf) {
                            local_next[idx] = I;
                            infected_at[idx] = day;
                            local_new++;
                        } else local_next[idx] = S;
                    } else {
                        local_next[idx] = S;
                    }
                } else if (cur == I) {
                    double rd = (double)rand_r(&rnd) / RAND_MAX;
                    if (rd < P.delta) {
                        local_next[idx] = D;
                    } else {
                        int since = (infected_at[idx] >= 0) ? (day - infected_at[idx]) : 0;
                        if (since >= P.incubation) {
                            double rr = (double)rand_r(&rnd) / RAND_MAX;
                            if (rr < P.gamma) local_next[idx] = R;
                            else local_next[idx] = I;
                        } else local_next[idx] = I;
                    }
                } else {
                    local_next[idx] = cur;
                }
            }
        }

        /* swap */
        State *tmp = local; local = local_next; local_next = tmp;

        /* compute local stats */
        long localS = 0, localI = 0, localR = 0, localD = 0;
        for (int i = 0; i < local_rows; ++i) {
            for (int j = 0; j < GRID_SIZE; ++j) {
                State v = local[i * GRID_SIZE + j];
                if (v == S) localS++;
                else if (v == I) localI++;
                else if (v == R) localR++;
                else localD++;
            }
        }

        long globalS = 0, globalI = 0, globalR = 0, globalD = 0, globalNew = 0;
        MPI_Reduce(&localS, &globalS, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&localI, &globalI, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&localR, &globalR, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&localD, &globalD, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
        MPI_Reduce(&local_new, &globalNew, 1, MPI_LONG, MPI_SUM, 0, MPI_COMM_WORLD);

        if (rank == 0) {
            static long prevI = -1;
            double R0 = (prevI > 0) ? (double)globalNew / (double)prevI : 0.0;
            prevI = globalI;
            fprintf(sf, "%d,%ld,%ld,%ld,%ld,%ld,%.6f\n", day, globalS, globalI, globalR, globalD, globalNew, R0);
            fflush(sf);
            if (day % 7 == 0) {
                printf("Day %3d: S=%ld I=%ld R=%ld D=%ld new=%ld R0=%.3f\n",
                       day, globalS, globalI, globalR, globalD, globalNew, R0);
            }
        }

        /* write tiles every 7 days (optional). Each rank writes its local block as PGM */
        if (day % 7 == 0) {
            char fname[256];
            snprintf(fname, sizeof(fname), "results/tiles/day_%03d_rank_%04d.pgm", day, rank);
            FILE *f = fopen(fname, "wb");
            if (f) {
                fprintf(f, "P5\n%d %d\n255\n", GRID_SIZE, local_rows);
                unsigned char *buf = malloc((size_t)GRID_SIZE * local_rows);
                for (int i = 0; i < local_rows; ++i) {
                    for (int j = 0; j < GRID_SIZE; ++j) {
                        State v = local[i * GRID_SIZE + j];
                        unsigned char pix = (v == S) ? 0 : (v == I ? 200 : (v == R ? 120 : 255));
                        buf[i * GRID_SIZE + j] = pix;
                    }
                }
                fwrite(buf, 1, (size_t)GRID_SIZE * local_rows, f);
                free(buf);
                fclose(f);
            }
        }

    } /* end days */

    double t1 = MPI_Wtime();
    if (rank == 0) {
        printf("MPI total time: %.3f s\n", t1 - t0);
        if (sf) fclose(sf);
    }

    free(recv_top); free(recv_bottom); free(send_top); free(send_bottom);
    free(local); free(local_next); free(infected_at);
    MPI_Finalize();
    return 0;
}
