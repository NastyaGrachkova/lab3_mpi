#include <stdio.h>
#include <stdlib.h>

static double uniform(double a, double b)
{
    return a + (b - a) * (rand() / (double)RAND_MAX);
}

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "usage: %s n filename\n", argv[0]);
        return 1;
    }

    int n = atoi(argv[1]);
    if (n <= 0) {
        fprintf(stderr, "n must be > 0\n");
        return 1;
    }

    FILE *f = fopen(argv[2], "w");
    if (!f) {
        perror(argv[2]);
        return 1;
    }

    srand(1);
    fprintf(f, "%d\n", n);
    for (int i = 0; i < n; i++) {
        double mass = uniform(1e20, 1e24);
        double x = uniform(-1e11, 1e11);
        double y = uniform(-1e11, 1e11);
        double z = uniform(-1e11, 1e11);
        double vx = uniform(-1e3, 1e3);
        double vy = uniform(-1e3, 1e3);
        double vz = uniform(-1e3, 1e3);
        fprintf(f, "%.16e %.16e %.16e %.16e %.16e %.16e %.16e\n",
                mass, x, y, z, vx, vy, vz);
    }

    fclose(f);
    return 0;
}
