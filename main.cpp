#include "header.h"
int main(int argc, char*argv[])
{
        int n, m,p, r, s, i, task = 22,k=0;
        std::string name;
	double eps = 1.e-15;
        double*A = nullptr;
        double*X = nullptr;
	double *rmax = nullptr;
	pthread_barrier_t barrier;
        double t1 = 0, t2=0, r1 = -1, r2 =-1;
	feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW | FE_UNDERFLOW);
        if(!((argc == 6 || argc == 7) &&
                        sscanf(argv[1], "%d", &n) == 1 &&
                        sscanf(argv[2], "%d", &m) == 1 &&
                        sscanf(argv[3], "%d", &p) == 1 &&
                        sscanf(argv[4], "%d", &r) == 1 && sscanf(argv[5], "%d", &s) == 1))
        {
                printf("Usage: %s n m r s\n", argv[0]);
                return 0;
        }
        if(n <= 0 || m <= 0 || p<=0 || r <= 0 || m > n)
        {
                printf("Usage: n>0 m>0 p>0 r>0 s and m<=n\n");
                return 0;
        }
        if(s == 0)
        {
                if(argc != 7)
                {
                        printf("Usage: %s n m r p 0 namefile.txt\n", argv[0]);
                        return 0;
                }
                else name = argv[6];
        }
	if(p> (n/m) + n % m)
		p = n/m;
	Args* ap = new Args[p];
	if(!ap)
	{
		printf("failed to allocate memory ap\n");
		return -1;
	}
	pthread_t *tid = new pthread_t[p];
	if(!tid)
	{
		printf("failed to allocate memory tid\n");
		delete[] ap;
                return -1;
	}
        A = new double[n * n];
	if(!A)
        {
                printf("failed to allocate memory A\n");
		delete[] ap;
		delete[] tid;
                return -1;
        }
	X = new double[n * n];
	rmax = new double[m];
	if(!X)
	{
		printf("failed to allocate memory X\n");
		delete[] A;
		delete[] ap;
		delete[] tid;
                return -1;
	}

	if(s==4)
		eps = 1.e-20;
	
	pthread_barrier_init(&barrier, NULL, p);
	for(i = 0;i<p;i++)
        {
                ap[i].A = A;
                ap[i].X = X;
                ap[i].p = p;
                ap[i].k = i;
                ap[i].name = name;
                ap[i].n = n;
                ap[i].m = m;
                ap[i].s = s;
		ap[i].eps = eps;
		ap[i].barrier = &barrier;
		ap[i].r = r;
		ap[i].rmax = rmax;
        }

	for(i=1;i<p;i++)
	{
		if(pthread_create(tid+i,0,thread_fun,ap+i))
		{
			printf("Thread %d not create\n",i);
			return -1;
		}
	}
	thread_fun(ap+0);

	for(i =1;i<p;i++)
		pthread_join(tid[i],0);

	for(k=0;k<p;k++)
		printf("Time thread %d: %.2f\n",k,ap[k].t_solve_k);
		
	r1 = ap[0].r1;
	r2 = ap[0].r2;
	t1 = ap[0].t_solve;
	t2 = ap[0].t_nev;
	printf ("%s : Task = %d Res1 = %e Res2 = %e T1 = %.2f T2 = %.2f S = %d N = %d M = %d P = %d\n",argv[0], task, r1, r2, t1, t2, s, n, m, p);
        delete[] A;
        delete[] X;
	delete[] ap;
	delete[] tid;
	delete[] rmax;
	pthread_barrier_destroy(&barrier);
        return 0;

}
