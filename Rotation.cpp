#include"header.h"
int Inverse(double* X, double* A, int n, int l, double Anorm, double eps)
{
	int i, j, t;
	for (i = 0; i < l; i++) {
		for (j = 0; j < l; j++) {
			X[i * n + j] = (i == j) ? 1.0 : 0.0;
		}
	}

	for (t = 0; t < l; t++) {
		for (i = l - 1; i >= 0; i--) {
			double sum = 0.0;

			if (fabs(A[i * n + i]) < eps * Anorm) return -1;

			j = i + 1;
			int remainder = (l - j) % 4;

			for (int k = 0; k < remainder; k++) {
				sum += A[i * n + j] * X[j * n + t];
				j++;
			}

			for (; j < l; j += 4) {
				sum += A[i * n + j] * X[j * n + t];
				sum += A[i * n + j + 1] * X[(j + 1) * n + t];
				sum += A[i * n + j + 2] * X[(j + 2) * n + t];
				sum += A[i * n + j + 3] * X[(j + 3) * n + t];
			}

			X[i * n + t] = (X[i * n + t] - sum) / A[i * n + i];
		}
	}
	return 0;
}
void Xmul_rotate (double *blockE, int m,int m1, int j, double *rcos,
		double *rsin, int l, int k)
{
	double cosk, sink, x, y;
	int p, q, c;
	int z = (j == k) ? l : m;
	if(j==k &&l==0)return;
	for (q = 0; q < m1 - 1; q++)
	{
		for (p = q + 1; p < m1; p++)
		{
			cosk = rcos[m * q + p];
			sink = rsin[m * q + p];
			for (c = 0; c < z; c++)
			{
				x = cosk * blockE[q * m + c] - sink * blockE[p * m + c];
				y = sink * blockE[q * m + c] + cosk * blockE[p * m + c];
				blockE[q * m + c] = x;
				blockE[p * m + c] = y;
			}

		}
	}
}
void Xmul_rotate2 (double *blockE, double *blockCE,
		int m1, int m2, int j, double *rcos, double *rsin, int l, int k)
{
	double cosk, sink, x, y;
	int p, q, c;
	int z = (j == k) ? l : m1;
	if(j==k && l==0) return;
	for (q = 0; q < m1; q++)
	{
		for (p = 0; p < m2; p++)
		{
			cosk = rcos[m1 * q + p];
			sink = rsin[m1 * q + p];
			for (c = 0; c < z; c++)
			{
				x = cosk * blockE[q * m1 + c] - sink * blockCE[p * m1 + c];
				y = sink * blockE[q * m1 + c] + cosk * blockCE[p * m1 + c];
				blockE[q * m1 + c] = x;
				blockCE[p * m1 + c] = y;
			}

		}
	}
}

int Rotation (Args* a, double *A, double *X,int n,int m,int id,int p,double eps,
		double *block, double *blockE, double *blockC, double *blockCE,double *rcos, double *rsin,
		double norm_mat, double *block1, double *blockE1, double *blockC1, double *blockCE1)
{
	int k = n / m, l = n-k*m;
	int r, j,i,t,c;
	double Anorm = norm_mat;
	if(Anorm<=1.e-64) return -1;
	pthread_barrier_wait(a->barrier);
	for (r = 0; r <k; r++) // шаги алгоритма
	{
		int start = r;
		if (id < (start % p))
			start = start - (start % p) + p + id; // start у всех разный по идее
		else
			start = start - (start % p) + id;
		if (start < k)
		{
			j = r;
			get_block(A, block, n, m, start, j);
			get_block(X, blockE, n, m, start, j);
			mul_fill_rotate(block, blockE, m, m, rcos, rsin, eps, Anorm);
			put_block(A, block, n, m, start, j);
			put_block(X, blockE, n, m, start, j);
			for (c = 0; c < r; c++)
			{
				get_block(X, blockE, n, m, start, c);
				Xmul_rotate(blockE, m, m, c, rcos, rsin, l, k);
				put_block(X, blockE, n, m, start, c);
			}
			for (j = r + 1; j < k; j++)	// насчитали матрицу rotaror теперь первая формула для j=r+1
			{
				get_block(A, block, n, m, start, j);
				get_block(X, blockE, n, m, start, j);
				mul_rotate(block, blockE, m, j, rcos, rsin, l, k);
				put_block(A, block, n, m, start, j);
				put_block(X, blockE, n, m, start, j);
			}
			if (l != 0)
			{
				get_block(A, block, n, m, start, j);
				get_block(X, blockE, n, m, start, j);
				mul_rotate(block, blockE, m, j, rcos, rsin, l, k);
				put_block(A, block, n, m, start, j);
				put_block(X, blockE, n, m, start, j);
			}
		}
		//формулы 3,4,5,6
		for (i = start + p; i < k; i += p) // r+id у меня тут проверяется
		{
			j = r;
			get_block (A, block, n, m, start, j);
			get_block (A, blockC, n, m, i, j);
			get_block (X, blockE, n, m, start, j);
			get_block (X, blockCE, n, m, i, j);
			mul_fill_rotate2(block, blockE, blockC, blockCE, m, m, rcos, rsin, eps,Anorm);
			put_block (A, block, n, m, start, j);
			put_block (A, blockC, n, m, i, j);
			put_block (X, blockE, n, m, start, j);
			put_block (X, blockCE, n, m, i, j);
			for(c=0;c<r;c++)
			{
				get_block (X, blockE, n, m, start, c);
				get_block (X, blockCE, n, m, i, c);
				Xmul_rotate2(blockE,blockCE,m,m,c,rcos,rsin,l,k);
				put_block (X, blockE, n, m, start, c);
				put_block (X, blockCE, n, m, i, c);
			}
			for (j = r + 1; j < k; j++)	//получили матрицу rotation теперь формула 3
			{

				get_block (A, block, n, m, start, j);
				get_block (A, blockC, n, m, i, j);
				get_block (X, blockE, n, m, start, j);
				get_block (X, blockCE, n, m, i, j);
				mul_rotate2 (block, blockE, blockC, blockCE, m, m, j, rcos,
						rsin, l, k);
				put_block (A, block, n, m, start, j);
				put_block (A, blockC, n, m, i, j);
				put_block (X, blockE, n, m, start, j);
				put_block (X, blockCE, n, m, i, j);
			}
			if(l!=0)
			{
				j = k;
				get_block (A, block, n, m, start, j);
				get_block (A, blockC, n, m, i, j);
				get_block (X, blockE, n, m, start, j);
				get_block (X, blockCE, n, m, i, j);
				mul_rotate2 (block, blockE, blockC, blockCE, m, m, j, rcos,
						rsin, l, k);
				put_block (A, block, n, m, start, j);
				put_block (A, blockC, n, m, i, j);
				put_block (X, blockE, n, m, start, j);
				put_block (X, blockCE, n, m, i, j);
			}
		}
		if(l!=0 && i==k)
		{
			i = k;			// реализация формул 5,6
			j = r;			//cначала насчитаем матрицу rotation
			get_block (A, block, n, m, start, j);
			get_block (A, blockC, n, m, i, j);
			get_block (X, blockE, n, m, start, j);
			get_block (X, blockCE, n, m, i, j);
			mul_fill_rotate2(block, blockE, blockC, blockCE, m, l, rcos, rsin, eps, Anorm);
			put_block (A, block, n, m, start, j);
			put_block (A, blockC, n, m, i, j);
			put_block (X, blockE, n, m, start, j);
			put_block (X, blockCE, n, m, i, j);
			for(c=0;c<r;c++)
			{
				get_block (X, blockE, n, m, start, c);
				get_block (X, blockCE, n, m, i, c);
				Xmul_rotate2(blockE,blockCE,m,l,c,rcos,rsin,l,k);
				put_block (X, blockE, n, m, start, c);
				put_block (X, blockCE, n, m, i, c);
			}	
			for (j = r + 1; j < k + 1; j++)	//получили матрицу rotation
			{

				get_block (A, block, n, m, start, j);
				get_block (A, blockC, n, m, i, j);
				get_block (X, blockE, n, m, start, j);
				get_block (X, blockCE, n, m, i, j);
				mul_rotate2 (block, blockE, blockC, blockCE, m, l, j, rcos, rsin, l,k);
				put_block (A, block, n, m, start, j);
				put_block (A, blockC, n, m, i, j);
				put_block (X, blockE, n, m, start, j);
				put_block (X, blockCE, n, m, i, j);
			}
		}
		pthread_barrier_wait(a->barrier);
		// теперь веселый этап с log2p
		if (p == 1)
			continue;
		int ii = 1;
		int id_new = start - r;
		int i_new = -1;
		int start_new1 = -1;
		if ((id_new % (ii * 2) == 0 || id_new % (ii * 2) == 1) && !(id_new == p - 1 && id_new % (ii * 2) == 0)) //зануляем start + ii строку
		{
			int start_new = start;
			if (id_new % (ii * 2) == 0)
			{
				i = start + ii;
				int end1 = r / 2 + 1;
				int end2 = (k + r) / 2 + 1;
				int end3 = ((k + r + 1) / 2) + 1;
				if (i < k)
				{
					i_new = i;
					start_new1 = start;
					j = r;		//cначала насчитаем матрицу rotation вот это они параллельно делают
					get_block(A, block1, n, m, start, j);
					get_block(A, blockC1, n, m, i, j);
					get_block(X, blockE1, n, m, start, j);
					get_block(X, blockCE1, n, m, i, j);
					mul_fill_rotate2(block1, blockE1, blockC1, blockCE1, m, m, rcos, rsin, eps, Anorm);
					for (c = 0; c < end1 && c < r; c++)
					{
						get_block(X, blockE, n, m, start, c);
						get_block(X, blockCE, n, m, i, c);
						Xmul_rotate2(blockE, blockCE, m, m, c, rcos, rsin, l, k);
						put_block(X, blockE, n, m, start, c);
						put_block(X, blockCE, n, m, i, c);
					}
					for (j = r + 1; j < end2 && j < k; j++)	//получили матрицу rotation теперь формула 3
					{

						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
							rsin, l, k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);
					}
					if (l != 0 && id_new == p - 1)
					{
						j = k;
						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
							rsin, l, k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);

					}

				}
				else if (i == k && l != 0)
				{
					i_new = i;
					start_new1 = start;
					j = r;			//cначала насчитаем матрицу rotation
					get_block(A, block1, n, m, start, j);
					get_block(A, blockC1, n, m, i, j);
					get_block(X, blockE1, n, m, start, j);
					get_block(X, blockCE1, n, m, i, j);
					mul_fill_rotate2(block1, blockE1, blockC1, blockCE1, m, l, rcos, rsin, eps, Anorm);
					for (c = 0; c < end1 && c < r; c++)
					{
						get_block(X, blockE, n, m, start, c);
						get_block(X, blockCE, n, m, i, c);
						Xmul_rotate2(blockE, blockCE, m, l, c, rcos, rsin, l, k);
						put_block(X, blockE, n, m, start, c);
						put_block(X, blockCE, n, m, i, c);
					}
					for (j = r + 1; j < end3 && j < k + 1; j++)	//получили матрицу rotation
					{

						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, l, j, rcos, rsin, l,
							k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);
					}
				}
				start = start_new;
			}
			else
			{
				i = start + ii - 1;
				start--;
				if (i < k)
				{

					j = r;		//cначала насчитаем матрицу rotation вот это они параллельно делают
					get_block(A, block, n, m, start, j);
					get_block(A, blockC, n, m, i, j);
					get_block(X, blockE, n, m, start, j);
					get_block(X, blockCE, n, m, i, j);
					mul_fill_rotate2(block, blockE, blockC, blockCE, m, m, rcos, rsin, eps, Anorm);
					for (c = (r / 2) + 1; c < r; c++)
					{
						get_block(X, blockE, n, m, start, c);
						get_block(X, blockCE, n, m, i, c);
						Xmul_rotate2(blockE, blockCE, m, m, c, rcos, rsin, l, k);
						put_block(X, blockE, n, m, start, c);
						put_block(X, blockCE, n, m, i, c);
					}
					for (j = ((k + r) / 2) + 1; j < k; j++)	//получили матрицу rotation теперь формула 3
					{

						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
							rsin, l, k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);
					}
					if (l != 0)
					{
						j = k;
						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
							rsin, l, k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);
					}

				}
				else if (i == k && l != 0)
				{
					j = r;			//cначала насчитаем матрицу rotation
					get_block(A, block, n, m, start, j);
					get_block(A, blockC, n, m, i, j);
					get_block(X, blockE, n, m, start, j);
					get_block(X, blockCE, n, m, i, j);
					mul_fill_rotate2(block, blockE, blockC, blockCE, m, l, rcos, rsin, eps, Anorm);
					for (c = (r / 2) + 1; c < r; c++)
					{
						get_block(X, blockE, n, m, start, c);
						get_block(X, blockCE, n, m, i, c);
						Xmul_rotate2(blockE, blockCE, m, l, c, rcos, rsin, l, k);
						put_block(X, blockE, n, m, start, c);
						put_block(X, blockCE, n, m, i, c);
					}
					for (j = (k + r + 1) / 2 + 1; j < k + 1; j++)	//получили матрицу rotation
					{

						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_rotate2(block, blockE, blockC, blockCE, m, l, j, rcos, rsin, l,
							k);
						put_block(A, block, n, m, start, j);
						put_block(A, blockC, n, m, i, j);
						put_block(X, blockE, n, m, start, j);
						put_block(X, blockCE, n, m, i, j);
					}
				}
				start = start_new;
			}

		}
		pthread_barrier_wait(a->barrier); // ждем пока все занулят
		if (i_new >= 0)
		{
			put_block(A, block1, n, m, start_new1, r);
			put_block(A, blockC1, n, m, i_new, r);
			put_block(X, blockE1, n, m, start_new1, r);
			put_block(X, blockCE1, n, m, i_new, r);
		}
		pthread_barrier_wait(a->barrier); // ждем пока все занулят


		// разбиение
		int konec = l != 0 ? k - r + 1 : k - r;
		for (ii = 2; ii < p && ii < konec; ii *= 2) // тут реализация формул 3,4,5,6 и есть зависимость от l
		{

			int id_new = start - r;
			int i_new = -1;
			int start_new1 = -1;
			if ((id_new % (ii * 2) == 0 || id_new % (ii * 2) == 1 || id_new % (ii * 2) == 2)
				&& !(id_new == p - 1 && id_new % (ii * 2) == 0)) //зануляем start + ii строку
			{
				int start_new = start;
				int num1 = id_new % (ii * 2);
				if (id_new % (ii * 2) == 0)
				{
					i = start + ii;
					int end1 = r / 3;
					int end2 = r + 1 + (k - r - 1) / 3;
					int end3 = r + 1 + ((k - r) / 3);
					if (i < k)
					{
						i_new = i;
						start_new1 = start;
						j = r;		//cначала насчитаем матрицу rotation вот это они параллельно делают
						get_block(A, block1, n, m, start, j);
						get_block(A, blockC1, n, m, i, j);
						get_block(X, blockE1, n, m, start, j);
						get_block(X, blockCE1, n, m, i, j);
						mul_fill_rotate2(block1, blockE1, blockC1, blockCE1, m, m, rcos, rsin, eps, Anorm);
						for (c = 0; c < end1 && c < r; c++)
						{
							get_block(X, blockE, n, m, start, c);
							get_block(X, blockCE, n, m, i, c);
							Xmul_rotate2(blockE, blockCE, m, m, c, rcos, rsin, l, k);
							put_block(X, blockE, n, m, start, c);
							put_block(X, blockCE, n, m, i, c);
						}
						for (j = r + 1; j < end2 && j < k; j++)	//получили матрицу rotation теперь формула 3
						{

							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
								rsin, l, k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);
						}
						if (l != 0 && id_new == p - 1)
						{
							j = k;
							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
								rsin, l, k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);

						}

					}
					else if (i == k && l != 0)
					{
						i_new = i;
						start_new1 = start;
						j = r;			//cначала насчитаем матрицу rotation
						get_block(A, block1, n, m, start, j);
						get_block(A, blockC1, n, m, i, j);
						get_block(X, blockE1, n, m, start, j);
						get_block(X, blockCE1, n, m, i, j);
						mul_fill_rotate2(block1, blockE1, blockC1, blockCE1, m, l, rcos, rsin, eps, Anorm);
						for (c = 0; c < end1 && c < r; c++)
						{
							get_block(X, blockE, n, m, start, c);
							get_block(X, blockCE, n, m, i, c);
							Xmul_rotate2(blockE, blockCE, m, l, c, rcos, rsin, l, k);
							put_block(X, blockE, n, m, start, c);
							put_block(X, blockCE, n, m, i, c);
						}
						for (j = r + 1; j < end3 && j < k + 1; j++)	//получили матрицу rotation
						{

							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, l, j, rcos, rsin, l,
								k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);
						}
					}
					start = start_new;
				}
				else
				{
					i = start + ii - num1;
					start -= num1;
					if (i < k)
					{

						j = r;		//cначала насчитаем матрицу rotation вот это они параллельно делают
						int s1 = num1 * r / 3;
						int e1 = num1 == 2 ? r : (2 * r / 3);
						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_fill_rotate2(block, blockE, blockC, blockCE, m, m, rcos, rsin, eps, Anorm);
						for (c = s1; c < e1; c++)
						{
							get_block(X, blockE, n, m, start, c);
							get_block(X, blockCE, n, m, i, c);
							Xmul_rotate2(blockE, blockCE, m, m, c, rcos, rsin, l, k);
							put_block(X, blockE, n, m, start, c);
							put_block(X, blockCE, n, m, i, c);
						}
						s1 = r + 1 + ((k - r - 1) * num1 / 3);
						e1 = num1 == 2 ? k : (r + 1 + (2 * (k - r - 1) / 3));
						for (j = s1; j < e1; j++) //получили матрицу rotation теперь формула 3
						{

							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
								rsin, l, k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);
						}
						if (l != 0 && num1 == 2)
						{
							j = k;
							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, m, j, rcos,
								rsin, l, k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);
						}

					}
					else if (i == k && l != 0)
					{
						j = r;			//cначала насчитаем матрицу rotation
						int s1 = num1 * r / 3;
						int e1 = num1 == 2 ? r : (2 * r / 3);
						get_block(A, block, n, m, start, j);
						get_block(A, blockC, n, m, i, j);
						get_block(X, blockE, n, m, start, j);
						get_block(X, blockCE, n, m, i, j);
						mul_fill_rotate2(block, blockE, blockC, blockCE, m, l, rcos, rsin, eps, Anorm);
						for (c = s1; c < e1; c++)
						{
							get_block(X, blockE, n, m, start, c);
							get_block(X, blockCE, n, m, i, c);
							Xmul_rotate2(blockE, blockCE, m, l, c, rcos, rsin, l, k);
							put_block(X, blockE, n, m, start, c);
							put_block(X, blockCE, n, m, i, c);
						}
						s1 = r + 1 + ((k - r) * num1 / 3);
						e1 = num1 == 2 ? k + 1 : (r + 1 + (2 * (k - r) / 3));
						for (j = s1; j < e1; j++)	//получили матрицу rotation
						{

							get_block(A, block, n, m, start, j);
							get_block(A, blockC, n, m, i, j);
							get_block(X, blockE, n, m, start, j);
							get_block(X, blockCE, n, m, i, j);
							mul_rotate2(block, blockE, blockC, blockCE, m, l, j, rcos, rsin, l,
								k);
							put_block(A, block, n, m, start, j);
							put_block(A, blockC, n, m, i, j);
							put_block(X, blockE, n, m, start, j);
							put_block(X, blockCE, n, m, i, j);
						}
					}
					start = start_new;
				}

			}
			pthread_barrier_wait(a->barrier); // ждем пока все занулят
			if (i_new >= 0)
			{
				put_block(A, block1, n, m, start_new1, r);
				put_block(A, blockC1, n, m, i_new, r);
				put_block(X, blockE1, n, m, start_new1, r);
				put_block(X, blockCE1, n, m, i_new, r);
			}
			pthread_barrier_wait(a->barrier); // ждем пока все занулят
		}
	}

	if(l!=0) // чья память тот и зануляет
	{
		r = k;			// последний шаг алгоритма с блоком l*l
		j = k;
		get_block (A, block, n, m, r, j);
		get_block (X, blockE, n, m, r, j);
		mul_fill_rotate (block, blockE, m,l, rcos, rsin, eps, Anorm);
		pthread_barrier_wait(a->barrier);
		if((k%p) == id)
		{
			put_block (A, block, n, m, r, j);
			put_block (X, blockE, n, m, r, j);
		}

		for(c = id;c<r;c+=p)
		{
			get_block(X,blockE,n,m,r,c);
			Xmul_rotate(blockE,m,l,c,rcos,rsin,l,k);
			put_block(X,blockE,n,m,r,c);
		}

	}
	//Обратный ход метода Гаусса
#if 1	
	pthread_barrier_wait(a->barrier);
	for(i = id;i<k;i+=p)
	{
		get_block(A,block,n,m,i,i);
		if(Inverse(blockCE,block,m,m,Anorm,eps)!=0)
		{	
			a->err = -1;
			reduce_sum(p,&(a->err),1);
			return -1;
		}
		for(j = i+1;j<k;j++)
		{
			get_block(A,blockE,n,m,i,j);
			Block_multiplication(block,blockCE,blockE,m,m,m,m);
			put_block(A,block,n,m,i,j);
		}
		if(l!=0)
		{
			j = k;
			get_block(A,blockE,n,m,i,j);
			Block_multiplication(block,blockCE,blockE,m,l,m,m);
			put_block(A,block,n,m,i,j);
		}
		for(t = 0;t<k;t++)
		{
			get_block(X,blockE,n,m,i,t);
			Block_multiplication(block,blockCE,blockE,m,m,m,m);
			put_block(X,block,n,m,i,t);
		}
		if(l!=0)
		{
			t = k;
			get_block(X,blockE,n,m,i,t);
			Block_multiplication(block,blockCE,blockE,m,l,m,m);
			put_block(X,block,n,m,i,t);
		}
	}
	if(l!=0 && i == k)
	{
		i = k;
		get_block(A,block,n,m,i,i);
		if(Inverse(blockCE,block,m,l,Anorm,eps)!=0)
		{	
			a->err = -1;
			reduce_sum(p,&(a->err),1);
			return -1;
		}
		for(t = 0;t<k;t++)
		{
			get_block(X,blockE,n,m,i,t);
			Block_multiplication(block,blockCE,blockE,l,m,l,m);
			put_block(X,block,n,m,i,t);
		}
		if(l!=0)
		{
			t = k;
			get_block(X,blockE,n,m,i,t);
			Block_multiplication(block,blockCE,blockE,l,l,l,m);
			put_block(X,block,n,m,i,t);
		}
	}

	reduce_sum(p,&(a->err),1);
	if(a->err<0)
		return -1;
	int chunk = k / p;           // Базовая часть
	int remainder = k % p;       // Остаток
	int start, end;

	if (id < remainder) {
		// Первые 'remainder' потоков получают на 1 элемент больше
		start = id * (chunk + 1);
		end = start + (chunk + 1);
	} else {
		// Остальные потоки получают по chunk элементов
		start = remainder * (chunk + 1) + (id - remainder) * chunk;
		end = start + chunk;
	}
	if(id == p-1 || end>k)
		end = k;	
	for (i = k - 1; i >= 0; i--) {
		for (j = start; j < end; j++) {
			get_block(X, blockE, n, m, i, j);
			for (t = i + 1; t < k; t++) {
				get_block(A, block, n, m, i, t);
				get_block(X, blockCE, n, m, t, j);
				Block_mult_diff(blockE, block, blockCE, m, m, m,m);
			}
			if (l != 0) {
				get_block(A, block, n, m, i, k);
				get_block(X, blockCE, n, m, k, j);
				Block_mult_diff(blockE, block, blockCE, m, m, l,m);
			}
			put_block(X,blockE,n,m,i,j);
		}
		if (l!= 0 && j == k) {
			get_block(X, blockE, n, m, i, k);
			for (t = i + 1; t < k; t++) {
				get_block(A, block, n, m, i, t);
				get_block(X, blockCE, n, m, t, k);
				Block_mult_diff(blockE, block, blockCE, m, l, m,m);
			}
			get_block(A, block, n, m, i, k);
			get_block(X, blockCE, n,m, k,k);
			Block_mult_diff(blockE, block, blockCE, m, l, l,m);
			put_block(X, blockE, n, m, i, k);
		}
		//pthread_barrier_wait(a->barrier);
	}
#endif
	pthread_barrier_wait(a->barrier);
	return 0;
}
void mul_rotate (double *block, double *blockE, int m, int j, double *rcos,
		double *rsin, int l, int k)
{
	double cosk, sink, x, y;
	int p, q, c;
	int z = (j == k) ? l : m;
	if(j==k &&l==0)return;
	for (q = 0; q < m - 1; q++)
	{
		for (p = q + 1; p < m; p++)
		{
			cosk = rcos[m * q + p];
			sink = rsin[m * q + p];
			for (c = 0; c < z; c++)	//произведение матриц поворота на Ar,j
			{
				x = cosk * block[q * m + c] - sink * block[p * m + c];
				y = sink * block[q * m + c] + cosk * block[p * m + c];
				block[q * m + c] = x;
				block[p * m + c] = y;
				x = cosk * blockE[q * m + c] - sink * blockE[p * m + c];
				y = sink * blockE[q * m + c] + cosk * blockE[p * m + c];
				blockE[q * m + c] = x;
				blockE[p * m + c] = y;
			}

		}
	}
}

int mul_fill_rotate2 (double *block, double *blockE, double *blockC,
		double *blockCE, int m1, int m2, double *rcos, double *rsin,
		double eps, double Anorm)
{
	double cosk, sq, sink, x, y;
	int p, q, c;
	for (q = 0; q < m1; q++)
	{
		for (p = 0; p < m2; p++)
		{
			x = block[q * m1 + q];	//насчитываем cos и sin в матрицах поворота
			y = blockC[p * m1 + q];
			sq = (sqrt (x * x + y * y));
			if (sq< eps * Anorm)
			{
				rcos[m1 * q + p] = 1;
				rsin[m1 * q + p] = 0;
				block[q * m1 + q] = 0;
				blockC[p * m1 + q] = 0;
				continue;
			}
			rcos[m1 * q + p] = x / sq;
			rsin[m1 * q + p] = -y / sq;
			cosk = rcos[m1 * q + p];
			sink = rsin[m1 * q + p];

			for (c = 0; c < m1; c++)
			{
				x = cosk * block[q * m1 + c] - sink * blockC[p * m1 + c];
				y = sink * block[q * m1 + c] + cosk * blockC[p * m1 + c];

				block[q * m1 + c] = x;
				blockC[p * m1 + c] = y;
				x = cosk * blockE[q * m1 + c] - sink * blockCE[p * m1 + c];
				y = sink * blockE[q * m1 + c] + cosk * blockCE[p * m1 + c];
				blockE[q * m1 + c] = x;
				blockCE[p * m1 + c] = y;
			}
			blockC[p * m1 + q] = 0.0;

		}
	}
	return 0;

}

void mul_rotate2 (double *block, double *blockE, double *blockC, double *blockCE,
		int m1, int m2, int j, double *rcos, double *rsin, int l, int k)
{
	double cosk, sink, x, y;
	int p, q, c;
	int z = (j == k) ? l : m1;
	if(j==k && l==0) return;
	for (q = 0; q < m1; q++)
	{
		for (p = 0; p < m2; p++)
		{
			cosk = rcos[m1 * q + p];
			sink = rsin[m1 * q + p];
			for (c = 0; c < z; c++)
			{
				x = cosk * block[q * m1 + c] - sink * blockC[p * m1 + c];
				y = sink * block[q * m1 + c] + cosk * blockC[p * m1 + c];
				block[q * m1 + c] = x;
				blockC[p * m1 + c] = y;
				x = cosk * blockE[q * m1 + c] - sink * blockCE[p * m1 + c];
				y = sink * blockE[q * m1 + c] + cosk * blockCE[p * m1 + c];
				blockE[q * m1 + c] = x;
				blockCE[p * m1 + c] = y;
			}

		}
	}
}

int mul_fill_rotate (double *block, double *blockE, int m,int m2, double *rcos,
		double *rsin, double eps, double Anorm)
{
	int q, p, c;
	double cosk, sink, x, y, sq;
	for (q = 0; q < m2 - 1; q++)
	{
		for (p = q + 1; p < m2; p++)
		{
			x = block[q * m + q];	//насчитываем cos и sin в матрицах поворота
			y = block[p * m + q];
			sq = (sqrt (x * x + y * y));
			if (sq < eps * Anorm)
			{
				rcos[m * q + p] = 1;
				rsin[m * q + p] = 0;
				block[q * m + q] = 0;
				block[p * m + q] = 0;
				continue;
			}
			rcos[m * q + p] = x / sq;
			rsin[m * q + p] = -y / sq;
			cosk = rcos[m * q + p];
			sink = rsin[m * q + p];
			for (c = 0; c < m2; c++)	//произведение матриц поворота на Ar,j
			{
				x = cosk * block[q * m + c] - sink * block[p * m + c];
				y = sink * block[q * m + c] + cosk * block[p * m + c];
				block[q * m + c] = x;
				block[p * m + c] = y;
				x = cosk * blockE[q * m + c] - sink * blockE[p * m + c];
				y = sink * blockE[q * m + c] + cosk * blockE[p * m + c];
				blockE[q * m + c] = x;
				blockE[p * m + c] = y;

			}
			block[p * m + q] = 0.0;

		}
	}
	return 0;

}

void get_block (double *matr, double *block, int real_n, int block_n, int i, int j)
{
	int k = real_n / block_n;
	int l = real_n - k * block_n;
	int width = (j < k ? block_n : l);
	int height = (i < k ? block_n : l);
	int row, col;

	double *source_block = matr + i * real_n * block_n + j * block_n;

	for (row = 0; row < height; row++)
	{
		for (col = 0; col < width; col++)
		{
			block[row * block_n + col] = source_block[row * real_n + col];
		}
	}
}

void put_block (double *matr, double *block, int real_n, int block_n, int i, int j)
{
	int k = real_n / block_n;
	int l = real_n - k * block_n;
	int width = (j < k ? block_n : l);
	int height = (i < k ? block_n : l);
	int row, col;

	double *target_block = matr + i * real_n * block_n + j * block_n;

	for (row = 0; row < height; row++)
	{
		for (col = 0; col < width; col++)
		{
			target_block[row * real_n + col] = block[row * block_n + col];
		}
	}
}
void Block_mult_diff(double* Result, double* Block_A, double* Block_B, int row_A, int col_B, int col_row, const int m) {
	int row_l = row_A % 3;
	int col_l = col_B % 3;
	int row_k = (row_A - row_l) / 3;
	int col_k = (col_B - col_l) / 3;
	double res_00 = 0, res_01 = 0, res_02 = 0;
	double res_10 = 0, res_11 = 0, res_12 = 0;
	double res_20 = 0, res_21 = 0, res_22 = 0;
	int col_row1 = col_row;
	col_B = m;
	row_A = m;
	col_row = m;
	for (int b_i = 0; b_i < row_k; b_i++) {
		for (int b_j = 0; b_j < col_k; b_j++) {
			res_00 = 0, res_01 = 0, res_02 = 0;
			res_10 = 0, res_11 = 0, res_12 = 0;
			res_20 = 0, res_21 = 0, res_22 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_01 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_02 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				res_10 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_11 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_12 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				res_20 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_21 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_22 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];
			}

			Result[b_i * 3 * col_B + b_j * 3] -= res_00; Result[b_i * 3 * col_B + b_j * 3 + 1] -= res_01; Result[b_i * 3 * col_B + b_j * 3 + 2] -= res_02;
			Result[(b_i * 3 + 1) * col_B + b_j * 3] -= res_10; Result[(b_i * 3 + 1) * col_B + b_j * 3 + 1] -= res_11; Result[(b_i * 3 + 1) * col_B + b_j * 3 + 2] -= res_12;
			Result[(b_i * 3 + 2) * col_B + b_j * 3] -= res_20; Result[(b_i * 3 + 2) * col_B + b_j * 3 + 1] -= res_21; Result[(b_i * 3 + 2) * col_B + b_j * 3 + 2] -= res_22;
		}

		if (col_l != 0) {
			res_00 = 0, res_01 = 0, res_10 = 0;
			res_11 = 0, res_20 = 0, res_21 = 0;

			for (int s = 0; s < col_row1; s++) {
				if (col_l > 1) {
					res_01 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
					res_11 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
					res_21 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}

				res_00 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + col_k * 3];
				res_10 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3];
				res_20 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + col_k * 3];
			}

			Result[b_i * 3 * col_B + col_k * 3] -= res_00;
			Result[(b_i * 3 + 1) * col_B + col_k * 3] -= res_10;
			Result[(b_i * 3 + 2) * col_B + col_k * 3] -= res_20;

			if (col_l > 1) {
				Result[b_i * 3 * col_B + col_k * 3 + 1] -= res_01;
				Result[(b_i * 3 + 1) * col_B + col_k * 3 + 1] -= res_11;
				Result[(b_i * 3 + 2) * col_B + col_k * 3 + 1] -= res_21;
			}
		}

	}

	if (row_l != 0) {
		for (int b_j = 0; b_j < col_k; b_j++) {
			res_00 = 0, res_01 = 0, res_02 = 0;
			res_10 = 0, res_11 = 0, res_12 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_01 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_02 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				if (row_l > 1) {
					res_10 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3];
					res_11 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
					res_12 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];
				}
			}

			Result[row_k * 3 * col_B + b_j * 3] -= res_00; Result[row_k * 3 * col_B + b_j * 3 + 1] -= res_01; Result[row_k * 3 * col_B + b_j * 3 + 2] -= res_02;

			if (row_l > 1) {
				Result[(row_k * 3 + 1) * col_B + b_j * 3] -= res_10; Result[(row_k * 3 + 1) * col_B + b_j * 3 + 1] -= res_11; Result[(row_k * 3 + 1) * col_B + b_j * 3 + 2] -= res_12;
			}
		}

		if (col_l != 0) {
			res_00 = 0, res_01 = 0;
			res_10 = 0, res_11 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[row_k * 3 * col_row + s] * Block_B[s * col_B + col_k * 3];
				if (col_l > 1) {
					res_01 += Block_A[row_k * 3 * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}
				if (row_l > 1) {
					res_10 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3];
				}
				if (col_l > 1 && row_l > 1) {
					res_11 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}
			}

			Result[row_k * 3 * col_B + col_k * 3] -= res_00;

			if (col_l > 1) {
				Result[row_k * 3 * col_B + col_k * 3 + 1] -= res_01;
			}

			if (row_l > 1) {
				Result[(row_k * 3 + 1) * col_B + col_k * 3] -= res_10;
			}

			if (row_l > 1 && col_l > 1) {
				Result[(row_k * 3 + 1) * col_B + col_k * 3 + 1] -= res_11;
			}
		}
	}
}
void Block_mult_add(double* Result, double* Block_A, double* Block_B, int row_A, int col_B, int col_row, const int m) {
	int row_l = row_A % 3;
	int col_l = col_B % 3;
	int row_k = (row_A - row_l) / 3;
	int col_k = (col_B - col_l) / 3;
	double res_00 = 0, res_01 = 0, res_02 = 0;
	double res_10 = 0, res_11 = 0, res_12 = 0;
	double res_20 = 0, res_21 = 0, res_22 = 0;
	int col_row1 = col_row;
	col_B = m;
	row_A = m;
	col_row = m;
	for (int b_i = 0; b_i < row_k; b_i++) {
		for (int b_j = 0; b_j < col_k; b_j++) {
			res_00 = 0, res_01 = 0, res_02 = 0;
			res_10 = 0, res_11 = 0, res_12 = 0;
			res_20 = 0, res_21 = 0, res_22 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_01 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_02 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				res_10 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_11 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_12 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				res_20 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_21 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_22 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];
			}

			Result[b_i * 3 * col_B + b_j * 3] += res_00; Result[b_i * 3 * col_B + b_j * 3 + 1] += res_01; Result[b_i * 3 * col_B + b_j * 3 + 2] += res_02;
			Result[(b_i * 3 + 1) * col_B + b_j * 3] += res_10; Result[(b_i * 3 + 1) * col_B + b_j * 3 + 1] += res_11; Result[(b_i * 3 + 1) * col_B + b_j * 3 + 2] += res_12;
			Result[(b_i * 3 + 2) * col_B + b_j * 3] += res_20; Result[(b_i * 3 + 2) * col_B + b_j * 3 + 1] += res_21; Result[(b_i * 3 + 2) * col_B + b_j * 3 + 2] += res_22;
		}

		if (col_l != 0) {
			res_00 = 0, res_01 = 0, res_10 = 0;
			res_11 = 0, res_20 = 0, res_21 = 0;

			for (int s = 0; s < col_row1; s++) {
				if (col_l > 1) {
					res_01 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
					res_11 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
					res_21 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}

				res_00 += Block_A[b_i * 3 * col_row + s] * Block_B[s * col_B + col_k * 3];
				res_10 += Block_A[(b_i * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3];
				res_20 += Block_A[(b_i * 3 + 2) * col_row + s] * Block_B[s * col_B + col_k * 3];
			}

			Result[b_i * 3 * col_B + col_k * 3] += res_00;
			Result[(b_i * 3 + 1) * col_B + col_k * 3] += res_10;
			Result[(b_i * 3 + 2) * col_B + col_k * 3] += res_20;

			if (col_l > 1) {
				Result[b_i * 3 * col_B + col_k * 3 + 1] += res_01;
				Result[(b_i * 3 + 1) * col_B + col_k * 3 + 1] += res_11;
				Result[(b_i * 3 + 2) * col_B + col_k * 3 + 1] += res_21;
			}
		}

	}

	if (row_l != 0) {
		for (int b_j = 0; b_j < col_k; b_j++) {
			res_00 = 0, res_01 = 0, res_02 = 0;
			res_10 = 0, res_11 = 0, res_12 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3];
				res_01 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
				res_02 += Block_A[(row_k * 3) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];

				if (row_l > 1) {
					res_10 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3];
					res_11 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 1];
					res_12 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + b_j * 3 + 2];
				}
			}

			Result[row_k * 3 * col_B + b_j * 3] += res_00; Result[row_k * 3 * col_B + b_j * 3 + 1] += res_01; Result[row_k * 3 * col_B + b_j * 3 + 2] += res_02;

			if (row_l > 1) {
				Result[(row_k * 3 + 1) * col_B + b_j * 3] += res_10; Result[(row_k * 3 + 1) * col_B + b_j * 3 + 1] += res_11; Result[(row_k * 3 + 1) * col_B + b_j * 3 + 2] += res_12;
			}
		}

		if (col_l != 0) {
			res_00 = 0, res_01 = 0;
			res_10 = 0, res_11 = 0;
			for (int s = 0; s < col_row1; s++) {
				res_00 += Block_A[row_k * 3 * col_row + s] * Block_B[s * col_B + col_k * 3];
				if (col_l > 1) {
					res_01 += Block_A[row_k * 3 * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}
				if (row_l > 1) {
					res_10 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3];
				}
				if (col_l > 1 && row_l > 1) {
					res_11 += Block_A[(row_k * 3 + 1) * col_row + s] * Block_B[s * col_B + col_k * 3 + 1];
				}
			}

			Result[row_k * 3 * col_B + col_k * 3] += res_00;

			if (col_l > 1) {
				Result[row_k * 3 * col_B + col_k * 3 + 1] += res_01;
			}

			if (row_l > 1) {
				Result[(row_k * 3 + 1) * col_B + col_k * 3] += res_10;
			}

			if (row_l > 1 && col_l > 1) {
				Result[(row_k * 3 + 1) * col_B + col_k * 3 + 1] += res_11;
			}
		}
	}
}
