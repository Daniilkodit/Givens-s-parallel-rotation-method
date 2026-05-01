#include"header.h"
void*thread_fun(void*pa)
{
	Args* a = (Args*)pa;
	double*A = a->A;
	double*X = a->X;
	int n = a->n;
	int m = a->m;
	int p = a->p;
	int id_thr = a->k;
	int r = a->r;
	std::string name = a->name;
	int s = a->s;
	double res = 0,norm_mat = 1;
	double r1 = -1,r2 = -1,t2 = 0;
	double*block = nullptr;
	double*rcos = nullptr;
	double*rsin = nullptr;
	double*blockE = nullptr;
	double*blockC = nullptr;
	double*blockCE = nullptr;
	 double*block1 = nullptr;
        double*blockE1 = nullptr;
        double*blockC1 = nullptr;
        double*blockCE1 = nullptr;


	cpu_set_t cpu;
	CPU_ZERO(&cpu);

	int n_cpus = get_nprocs();
	int cpu_id = n_cpus - 1 - (id_thr % n_cpus);

	CPU_SET(cpu_id, &cpu);
	pthread_t tid = pthread_self();
	pthread_setaffinity_np(tid, sizeof(cpu_set_t), &cpu);

	for(int i = id_thr*m;i<n;i+=p*m)
	{
		int h = std::min(m, n - i);
		memset(A+i*n,0,h*n*sizeof(double));
		memset(X+i*n,0,h*n*sizeof(double));
	}
	pthread_barrier_wait(a->barrier);	
	if(s==0)
	{
		res = 0.0;
		if(id_thr==0)
			res = Read_array(A,n,name);
		reduce_sum(p,&res,1); // если ошибка
		if(res<0)
		{
			a->err = -1;
			return 0;
		}
	}
	else
	{
		Ainit(A,n,m,s,id_thr,p);
	}
	if(id_thr==0)
	{
		for(int i=0;i<n;i++) // это грех параллелить
			X[i*n+i] = 1;
	}
#if 1
	block = new double[m * m]; // у каждого потока своя память очень важно
	blockE = new double[m * m];	
	blockCE = new double[m * m];
	blockC = new double[m * m];
	 block1 = new double[m * m]; // у каждого потока своя память очень важно
        blockE1 = new double[m * m];
        blockCE1 = new double[m * m];
        blockC1 = new double[m * m];
	rcos = new double[m * m]; //содержит наши косинусы
	rsin = new double[m * m]; //содержит наши косинусы
				 
#endif
	pthread_barrier_wait(a->barrier); // синхронизация чтобы A была заполнена		  

	if(id_thr == 0)
	{
		Print_matrix(n,n,r,A);
	}
	pthread_barrier_wait(a->barrier);
	norm_mat = Norm_matrix(A,n);
	double t_solve = get_full_time();
	double t_solve_k = get_cpu_time(); // это будет отработка k потока по вычислении невязки и метода
	Rotation(a,A,X,n,m,id_thr,p,a->eps,block,blockE,blockC,blockCE,rcos,rsin,norm_mat,block1,blockE1,blockC1,blockCE1);
	t_solve = get_full_time() - t_solve;
	a->t_solve = t_solve;
	double global_err = a->err; 
	reduce_sum(p,&global_err,1);
	if(global_err >= 0 && n <= 11000)
	{
		if (id_thr == 0)
			Print_matrix(n, n, r, X);
		if (s == 0)
		{
			if (id_thr == 0)
				Read_array(A, n, name);
		}
		else
			Ainit(A, n, m, s, id_thr, p);
#if 1
		pthread_barrier_wait(a->barrier);

		double t_nev = get_full_time();
		Discrepancy(a, A, X, n, m, id_thr, p, blockCE, blockE, block);
		t2 = get_full_time() - t_nev;

		if (id_thr == 0)
			r1 = a->r0;
		a->r0 = 0.0;

		pthread_barrier_wait(a->barrier);
		Discrepancy(a, A, X, n, m, id_thr, p, blockCE, blockE, block);

		if (id_thr == 0)
			r2 = a->r0;
#endif
	}
	else if (n > 11000 && global_err >= 0)
	{
		if (id_thr == 0)
			Print_matrix(n, n, r, X);
		r1 = 0.0;
		r2 = 0.0;
	}
	else
	{
		r1 = -1;
		r2 = -1;
	}
	pthread_barrier_wait(a->barrier);
	a->r1 = r1;
	a->r2 = r2;
	a->t_nev = t2;

	t_solve_k = get_cpu_time() - t_solve_k;
	a->t_solve_k = t_solve_k;
	delete[] rcos;
	delete[] rsin;
	delete[] blockCE;
	delete[] blockE;
	delete[] block;
	delete[] blockC;
	 delete[] blockCE1;
        delete[] blockE1;
        delete[] block1;
        delete[] blockC1;
	return nullptr;
}
