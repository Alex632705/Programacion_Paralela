/* src/sequential/sir_model.c
 * Versión secuencial corregida y limpia
 */

#define _POSIX_C_SOURCE 200112L
#define _USE_MATH_DEFINES

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#include <errno.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define GRID_SIZE 1000
#define DAYS 365
#define N (GRID_SIZE * GRID_SIZE)

typedef unsigned char State;
enum { SUSCEPTIBLE = 0, INFECTED = 1, RECOVERED = 2, DEAD = 3 };

typedef struct {
    double beta;
    double gamma;
    double delta;
    int incubation;
} EpiParams;

typedef struct {
    int susceptible;
    int infected;
    int recovered;
    int dead;
    int new_infections;
    double R0;
} DailyStats;

/* buffers contiguos */
static State *grid = NULL;
static State *next_grid = NULL;
static int *infected_at = NULL;
static DailyStats *stats = NULL;

static inline size_t idx(size_t i, size_t j) { return i * (size_t)GRID_SIZE + j; }

/* static inline to avoid warnings about external usage */
static inline int count_neighbors(int i, int j) {
    int cnt = 0;
    for (int di = -1; di <= 1; ++di) {
        for (int dj = -1; dj <= 1; ++dj) {
            if (di == 0 && dj == 0) continue;
            int ni = (i + di + GRID_SIZE) % GRID_SIZE;
            int nj = (j + dj + GRID_SIZE) % GRID_SIZE;
            if (grid[idx(ni, nj)] == INFECTED) cnt++;
        }
    }
    return cnt;
}

static void die_on_alloc_error(const char *name, int rc) {
    fprintf(stderr, "Allocation failed for %s: %s\n", name, strerror(rc));
    exit(EXIT_FAILURE);
}

void init_grid(int initial_infected, unsigned long seed) {
    /* reservar memoria con posix_memalign y comprobar retorno */
    int rc;
    rc = posix_memalign((void**)&grid, 64, N * sizeof(State));
    if (rc) die_on_alloc_error("grid", rc);
    rc = posix_memalign((void**)&next_grid, 64, N * sizeof(State));
    if (rc) die_on_alloc_error("next_grid", rc);
    rc = posix_memalign((void**)&infected_at, 64, N * sizeof(int));
    if (rc) die_on_alloc_error("infected_at", rc);

    for (size_t k = 0; k < N; ++k) {
        grid[k] = SUSCEPTIBLE;
        infected_at[k] = -1;
    }

    /* colocar infectados iniciales en círculo centrado */
    int center = GRID_SIZE / 2;
    int radius = (int) sqrt(initial_infected / M_PI);
    int placed = 0;
    for (int i = center - radius; i <= center + radius && placed < initial_infected; ++i) {
        for (int j = center - radius; j <= center + radius && placed < initial_infected; ++j) {
            if (i < 0 || i >= GRID_SIZE || j < 0 || j >= GRID_SIZE) continue;
            double d = sqrt((double)(i - center) * (i - center) + (double)(j - center) * (j - center));
            if (d <= radius) {
                grid[idx(i, j)] = INFECTED;
                infected_at[idx(i, j)] = 0;
                placed++;
            }
        }
    }

    /* stats */
    stats = calloc(DAYS, sizeof(DailyStats));
    if (!stats) { perror("calloc stats"); exit(EXIT_FAILURE); }

    srand((unsigned int)seed);
}

void free_grid() {
    free(grid);
    free(next_grid);
    free(infected_at);
    free(stats);
}

/* update completo */
void update_grid(const EpiParams *p, int day) {
    /* copiar estado previo (opcional, pero mantiene semántica) */
    memcpy(next_grid, grid, N * sizeof(State));

    for (int i = 0; i < GRID_SIZE; ++i) {
        for (int j = 0; j < GRID_SIZE; ++j) {
            size_t k = idx(i, j);
            State s = grid[k];

            if (s == SUSCEPTIBLE) {
                int infn = count_neighbors(i, j);
                if (infn > 0) {
                    double P = 1.0 - pow(1.0 - p->beta, infn);
                    if ((double)rand() / RAND_MAX < P) {
                        next_grid[k] = INFECTED;
                        infected_at[k] = day;
                    }
                }
            } else if (s == INFECTED) {
                int days_inf = day - infected_at[k];
                if ((double)rand() / RAND_MAX < p->delta) {
                    next_grid[k] = DEAD;
                } else if (days_inf >= p->incubation) {
                    if ((double)rand() / RAND_MAX < p->gamma) {
                        next_grid[k] = RECOVERED;
                    }
                }
            }
            /* RECOVERED/DEAD remain unchanged */
        }
    }

    /* swap buffers */
    State *tmp = grid; grid = next_grid; next_grid = tmp;
}

void compute_stats(int day) {
    int S = 0, I = 0, R = 0, D = 0, new_inf = 0;
    for (size_t k = 0; k < N; ++k) {
        switch (grid[k]) {
            case SUSCEPTIBLE: S++; break;
            case INFECTED: I++; break;
            case RECOVERED: R++; break;
            case DEAD: D++; break;
        }
        if (infected_at[k] == day) new_inf++;
    }
    stats[day].susceptible = S;
    stats[day].infected = I;
    stats[day].recovered = R;
    stats[day].dead = D;
    stats[day].new_infections = new_inf;
    stats[day].R0 = (day > 0 && stats[day-1].infected > 0) ? (double)new_inf / stats[day-1].infected : 0.0;
}

void save_stats(const char *fn) {
    FILE *f = fopen(fn, "w");
    if (!f) { perror("fopen stats"); return; }
    fprintf(f, "day,susceptible,infected,recovered,dead,new_infections,R0\n");
    for (int d = 0; d < DAYS; ++d) {
        fprintf(f, "%d,%d,%d,%d,%d,%d,%.6f\n",
                d,
                stats[d].susceptible,
                stats[d].infected,
                stats[d].recovered,
                stats[d].dead,
                stats[d].new_infections,
                stats[d].R0);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    unsigned long seed = (argc > 1) ? strtoul(argv[1], NULL, 10) : (unsigned long)time(NULL);
    EpiParams p = { .beta = 0.3, .gamma = 0.1, .delta = 0.01, .incubation = 14 };

    init_grid(100, seed);

    for (int day = 0; day < DAYS; ++day) {
        update_grid(&p, day);
        compute_stats(day);
        if (day % 7 == 0) {
            printf("Day %3d: S=%d I=%d R=%d D=%d new=%d R0=%.3f\n",
                   day,
                   stats[day].susceptible,
                   stats[day].infected,
                   stats[day].recovered,
                   stats[day].dead,
                   stats[day].new_infections,
                   stats[day].R0);
        }
    }

    save_stats("results/statistics_sequential.csv");
    free_grid();
    return 0;
}
