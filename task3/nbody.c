#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

static const double G = 6.67430e-11;

static void part_range(int n, int p, int rank, int *start, int *len)
{
    int base = n / p;
    int rem = n % p;
    *len = base + (rank < rem ? 1 : 0);
    *start = rank * base + (rank < rem ? rank : rem);
}

static int read_input(const char *fname, int *n,
                      double **m, double **x, double **y, double **z,
                      double **vx, double **vy, double **vz)
{
    FILE *f = fopen(fname, "r");
    if (!f) {
        perror(fname);
        return -1;
    }
    if (fscanf(f, "%d", n) != 1 || *n <= 0) {
        fclose(f);
        return -1;
    }
    int nb = *n;
    *m = malloc(sizeof(double) * nb);
    *x = malloc(sizeof(double) * nb);
    *y = malloc(sizeof(double) * nb);
    *z = malloc(sizeof(double) * nb);
    *vx = malloc(sizeof(double) * nb);
    *vy = malloc(sizeof(double) * nb);
    *vz = malloc(sizeof(double) * nb);
    if (!*m || !*x || !*y || !*z || !*vx || !*vy || !*vz) {
        fclose(f);
        return -1;
    }
    for (int i = 0; i < nb; i++) {
        if (fscanf(f, "%lf %lf %lf %lf %lf %lf %lf",
                   &(*m)[i], &(*x)[i], &(*y)[i], &(*z)[i],
                   &(*vx)[i], &(*vy)[i], &(*vz)[i]) != 7) {
            fclose(f);
            return -1;
        }
    }
    fclose(f);
    return 0;
}

static void write_state(FILE *out, double t, int n,
                        const double *x, const double *y)
{
    fprintf(out, "%.6f", t);
    for (int i = 0; i < n; i++)
        fprintf(out, ",%.10e,%.10e", x[i], y[i]);
    fprintf(out, "\n");
}

static void step(int n, int i0, int ni,
                 const double *m,
                 double *x, double *y, double *z,
                 double *vx, double *vy, double *vz,
                 double dt)
{
    double *nx = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    double *ny = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    double *nz = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    double *nvx = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    double *nvy = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    double *nvz = malloc(sizeof(double) * (ni > 0 ? ni : 1));

    for (int k = 0; k < ni; k++) {
        int i = i0 + k;
        double Fx = 0.0, Fy = 0.0, Fz = 0.0;
        for (int j = 0; j < n; j++) {
            if (j == i)
                continue;
            double dx = x[j] - x[i];
            double dy = y[j] - y[i];
            double dz = z[j] - z[i];
            double r2 = dx * dx + dy * dy + dz * dz + 1e-30;
            double r = sqrt(r2);
            double F = G * m[i] * m[j] / (r2 * r);
            Fx += F * dx;
            Fy += F * dy;
            Fz += F * dz;
        }
        nx[k] = x[i] + vx[i] * dt;
        ny[k] = y[i] + vy[i] * dt;
        nz[k] = z[i] + vz[i] * dt;
        nvx[k] = vx[i] + Fx / m[i] * dt;
        nvy[k] = vy[i] + Fy / m[i] * dt;
        nvz[k] = vz[i] + Fz / m[i] * dt;
    }

    for (int k = 0; k < ni; k++) {
        int i = i0 + k;
        x[i] = nx[k];
        y[i] = ny[k];
        z[i] = nz[k];
        vx[i] = nvx[k];
        vy[i] = nvy[k];
        vz[i] = nvz[k];
    }

    free(nx);
    free(ny);
    free(nz);
    free(nvx);
    free(nvy);
    free(nvz);
}

static void gather_one(const double *full, int i0, int ni,
                       int *counts, int *displs, double *out)
{
    double *local = malloc(sizeof(double) * (ni > 0 ? ni : 1));
    for (int k = 0; k < ni; k++)
        local[k] = full[i0 + k];
    MPI_Allgatherv(local, ni, MPI_DOUBLE, out, counts, displs, MPI_DOUBLE, MPI_COMM_WORLD);
    free(local);
}

static void share_state(int i0, int ni, int *counts, int *displs,
                        double *x, double *y, double *z,
                        double *vx, double *vy, double *vz)
{
    gather_one(x, i0, ni, counts, displs, x);
    gather_one(y, i0, ni, counts, displs, y);
    gather_one(z, i0, ni, counts, displs, z);
    gather_one(vx, i0, ni, counts, displs, vx);
    gather_one(vy, i0, ni, counts, displs, vy);
    gather_one(vz, i0, ni, counts, displs, vz);
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank, p;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &p);

    if (argc < 3) {
        if (rank == 0)
            fprintf(stderr, "usage: %s t_end input.txt [dt] [output.csv]\n", argv[0]);
        MPI_Finalize();
        return 1;
    }

    double t_end = atof(argv[1]);
    const char *infile = argv[2];
    double dt = argc >= 4 ? atof(argv[3]) : 0.01;
    const char *outfile = argc >= 5 ? argv[4] : "trajectory.csv";

    int n = 0;
    double *m = NULL, *x = NULL, *y = NULL, *z = NULL;
    double *vx = NULL, *vy = NULL, *vz = NULL;

    if (rank == 0) {
        if (read_input(infile, &n, &m, &x, &y, &z, &vx, &vy, &vz) != 0) {
            fprintf(stderr, "не удалось прочитать %s\n", infile);
            n = -1;
        }
    }
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (n < 0) {
        MPI_Finalize();
        return 1;
    }

    if (rank != 0) {
        m = malloc(sizeof(double) * n);
        x = malloc(sizeof(double) * n);
        y = malloc(sizeof(double) * n);
        z = malloc(sizeof(double) * n);
        vx = malloc(sizeof(double) * n);
        vy = malloc(sizeof(double) * n);
        vz = malloc(sizeof(double) * n);
    }

    MPI_Bcast(m, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(x, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(y, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(z, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(vx, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(vy, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(vz, n, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    int *counts = malloc(sizeof(int) * p);
    int *displs = malloc(sizeof(int) * p);
    for (int r = 0; r < p; r++)
        part_range(n, p, r, &displs[r], &counts[r]);
    int i0 = displs[rank];
    int ni = counts[rank];

    FILE *out = NULL;
    if (rank == 0) {
        out = fopen(outfile, "w");
        if (!out) {
            perror(outfile);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        write_state(out, 0.0, n, x, y);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();

    double t = 0.0;
    while (t < t_end - 1e-9) {
        step(n, i0, ni, m, x, y, z, vx, vy, vz, dt);
        share_state(i0, ni, counts, displs, x, y, z, vx, vy, vz);
        t += dt;
        if (rank == 0)
            write_state(out, t, n, x, y);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double t1 = MPI_Wtime();
    if (rank == 0) {
        fclose(out);
        printf("Elapsed: %.6f sec\n", t1 - t0);
    }

    free(counts);
    free(displs);
    free(m);
    free(x);
    free(y);
    free(z);
    free(vx);
    free(vy);
    free(vz);
    MPI_Finalize();
    return 0;
}
