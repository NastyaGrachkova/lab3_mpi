#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <mpi.h>

int RankAt(int r, int c, int q)
{
	r = (r % q + q) % q;
	c = (c % q + q) % q;
	return r * q + c;
}

void MultiplyAdd(double *a, double *b, double *c, int m)
{
	for (int i = 0; i < m; i++)
		for (int j = 0; j < m; j++)
		{
			double sum = 0;
			for (int k = 0; k < m; k++)
				sum += a[i * m + k] * b[k * m + j];
			c[i * m + j] += sum;
		}
}

int main(int argc, char **argv)
{
	int comm_sz, my_rank;
	MPI_Init(&argc, &argv);
	MPI_Comm_size(MPI_COMM_WORLD, &comm_sz);
	MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);

	if (argc < 2)
	{
		if (my_rank == 0) printf("Запуск: mpiexec -n <p> ./cannon <n> [1]\n");
		MPI_Finalize();
		return 0;
	}
	int n = atoi(argv[1]);
	int check = (argc > 2);

	int q = (int)round(sqrt(comm_sz));   
	if (q * q != comm_sz || n % q != 0)
	{
		if (my_rank == 0)
			printf("Число процессов должно быть квадратом (1, 4, 9, 16), а n делиться на %d\n", q);
		MPI_Finalize();
		return 0;
	}
	int nb = n / q;              /* размер одного блока */
	int row = my_rank / q;       /* строка в квадрате процессов */
	int col = my_rank % q;       /* столбец */
	double *A = malloc(n * n * sizeof(double));
	double *B = malloc(n * n * sizeof(double));
	if (my_rank == 0)
	{
		srand(1);
		for (int i = 0; i < n * n; i++)
		{
			A[i] = rand() % 10;
			B[i] = rand() % 10;
		}
	}
	MPI_Bcast(A, n * n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
	MPI_Bcast(B, n * n, MPI_DOUBLE, 0, MPI_COMM_WORLD);

	double *a = malloc(nb * nb * sizeof(double));   
	double *b = malloc(nb * nb * sizeof(double));   
	double *c = calloc(nb * nb, sizeof(double));    
	for (int i = 0; i < nb; i++)
		for (int j = 0; j < nb; j++)
		{
			a[i * nb + j] = A[(row * nb + i) * n + (col * nb + j)];
			b[i * nb + j] = B[(row * nb + i) * n + (col * nb + j)];
		}

	MPI_Barrier(MPI_COMM_WORLD);
	double start = MPI_Wtime();

	MPI_Sendrecv_replace(a, nb * nb, MPI_DOUBLE,
	                     RankAt(row, col - row, q), 0,    
	                     RankAt(row, col + row, q), 0,    
	                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	MPI_Sendrecv_replace(b, nb * nb, MPI_DOUBLE,
	                     RankAt(row - col, col, q), 1,
	                     RankAt(row + col, col, q), 1,
	                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);

	int left  = RankAt(row, col - 1, q);  
	int right = RankAt(row, col + 1, q);  
	int up    = RankAt(row - 1, col, q);  
	int down  = RankAt(row + 1, col, q);

	for (int step = 0; step < q; step++)
	{
		MultiplyAdd(a, b, c, nb);
		MPI_Sendrecv_replace(a, nb * nb, MPI_DOUBLE, left, 0, right, 0,
		                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
		MPI_Sendrecv_replace(b, nb * nb, MPI_DOUBLE, up, 1, down, 1,
		                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
	}

	double my_time = MPI_Wtime() - start, time;
	MPI_Reduce(&my_time, &time, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

	if (my_rank != 0)
	{
		MPI_Send(c, nb * nb, MPI_DOUBLE, 0, 2, MPI_COMM_WORLD);
	}
	else
	{
		double *C = malloc(n * n * sizeof(double));
		double *block = malloc(nb * nb * sizeof(double));
		for (int p = 0; p < comm_sz; p++)
		{
			if (p == 0)
				for (int i = 0; i < nb * nb; i++) block[i] = c[i];
			else
				MPI_Recv(block, nb * nb, MPI_DOUBLE, p, 2, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
			int r = p / q, cl = p % q;
			for (int i = 0; i < nb; i++)
				for (int j = 0; j < nb; j++)
					C[(r * nb + i) * n + (cl * nb + j)] = block[i * nb + j];
		}

		printf("%d %d %.6f", comm_sz, n, time);   /* процессы, размер, время */

		if (check)
		{
			double *R = calloc(n * n, sizeof(double));
			MultiplyAdd(A, B, R, n);
			double max_err = 0;
			for (int i = 0; i < n * n; i++)
				if (fabs(R[i] - C[i]) > max_err) max_err = fabs(R[i] - C[i]);
			printf(" max_err=%g", max_err);
			free(R);
		}
		printf("\n");
		free(C);
		free(block);
	}

	free(A); free(B); free(a); free(b); free(c);
	MPI_Finalize();
	return 0;
}
