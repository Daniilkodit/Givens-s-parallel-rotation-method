#include "header.h"
void Ainit(double* a, int n,int m, int s,int k, int p)
{
	int i, j,i2;
	for (i = k * m; i < n; i += p * m)
       	{
		int h = std::min(m, n - i);
		for (i2 = i; i2 < i + h; i2++)
	       	{
			for (j = 0; j < n; j++)
				a[i2 * n + j] = f(i2, j, n, s);
		}
	}
	
}
double f(int i,int j,int n,int s)
{
	switch(s)
	{
		case 1:
			return (n - std::max(i,j));
		case 2:
			return std::max(i,j) + 1;
		case 3:
			return fabs(i-j);
		case 4:
			return (1.0/ (i+j+1.0) );
		default:
            		return 0.0;
	}
}
void Print_matrix(int l, int n, int r, double*A)
{
        int i, j;
        int row, col;
        row = l > r ? r : l;
        col = n > r ? r : n;
        for(i = 0; i < row; i++)
        {
                for(j = 0; j < col; j++) printf(" %10.3e", A[i * n + j]);
                printf("\n");
        }
        printf("\n");
}
int Read_array(double* A, int n, const std::string& name)
{
    int i,j;
    std::ifstream in;
    in.open(name);
    if (!in.is_open())
    {
        printf("Ошибка: невозможно открыть файл %s\n", name.c_str());
        return -1;
    }
    for (i = 0; i < n; i++)
    {
        for (j = 0; j < n; j++)
        {
            if (!(in >> A[i * n + j]))
            {
                printf("Ошибка: недостаточно данных или неверный формат в файле %s\n", name.c_str());

                return -2;
            }
        }
    }
    in.close();
    return 0;
}
