#include "header.h"
// Надо параллелить((
void Discrepancy(Args*a, double*A, double*X, int n,int m,int id,int p,double* block,double*blockE,double* Res)
{
        int i, j, k =n/m, l = n-m*k,t;
	static pthread_mutex_t m1 = PTHREAD_MUTEX_INITIALIZER;
        if(n > 11000) return;
	for(t = 0;t<k;t++)
	{
		for(i = id;i < m;i += p)
                	a->rmax[i] = -1.0;

		pthread_barrier_wait(a->barrier); // заполнили rmax
		for(i = id;i < k;i += p)
		{

			j = 0;
                        get_block(A,block,n,m,i,j);
                        get_block(X,blockE,n,m,j,t);
                        Block_multiplication(Res,block,blockE,m,m,m,m);
			for(j=1;j<k;j++)
			{
			
				get_block(A,block,n,m,i,j);
				get_block(X,blockE,n,m,j,t);
				Block_mult_add(Res,block,blockE,m,m,m,m);
			}
			if(l!=0)
			{
				j = k;
				get_block(A,block,n,m,i,j);
                        	get_block(X,blockE,n,m,j,t);
                        	Block_mult_add(Res,block,blockE,m,m,l,m);
			}
			pthread_mutex_lock(&m1);
			Disr_block(Res,a->rmax,m,m,m);
			pthread_mutex_unlock(&m1);
		}
		if(l!=0 && i == k)
		{
			i = k;
			j = 0;
			get_block(A,block,n,m,i,j);
                        get_block(X,blockE,n,m,j,t);
                        Block_multiplication(Res,block,blockE,l,m,m,m);
			for(j=1;j<k;j++)
                        {

                                get_block(A,block,n,m,i,j);
                                get_block(X,blockE,n,m,j,t);
                                Block_mult_add(Res,block,blockE,l,m,m,m);
                        }
                        if(l!=0)
                        {
                                j = k;
                                get_block(A,block,n,m,i,j);
                                get_block(X,blockE,n,m,j,t);
                                Block_mult_add(Res,block,blockE,l,m,l,m);
                        }
			pthread_mutex_lock(&m1);
                        Disr_block(Res,a->rmax,m,m,l);
			pthread_mutex_unlock(&m1);
		}
		pthread_barrier_wait(a->barrier);
		if(id==0)
		{
			for(int w  =0;w<m;w++)
			{
				if(a->r0<a->rmax[w])
					a->r0 = a->rmax[w]; 
			}
		}
		pthread_barrier_wait(a->barrier);
	}
	if(l!=0)
	{
		t=k;
		for(i=id;i<m;i+=p)
			a->rmax[i] = -1.0;
		pthread_barrier_wait(a->barrier);
		for(i=id;i<k;i+=p)
		{
			j = 0;
			get_block(A,block,n,m,i,j);
			get_block(X,blockE,n,m,j,t);
			Block_multiplication(Res,block,blockE,m,l,m,m);
			for(j=1;j<k;j++)
			{

				get_block(A,block,n,m,i,j);
				get_block(X,blockE,n,m,j,t);
				Block_mult_add(Res,block,blockE,m,l,m,m);
			}
			if(l!=0)
			{
				j = k;
				get_block(A,block,n,m,i,j);
				get_block(X,blockE,n,m,j,t);
				Block_mult_add(Res,block,blockE,m,l,l,m);
			}
			pthread_mutex_lock(&m1);
			Disr_block(Res,a->rmax,m,l,m);
			pthread_mutex_unlock(&m1);
		}
		if(l!=0 && i == k)
		{
			i = k;
			j = 0;
			get_block(A,block,n,m,i,j);
			get_block(X,blockE,n,m,j,t);
			Block_multiplication(Res,block,blockE,l,l,m,m);
			for(j=1;j<k;j++)
			{

				get_block(A,block,n,m,i,j);
				get_block(X,blockE,n,m,j,t);
				Block_mult_add(Res,block,blockE,l,l,m,m);
			}
			if(l!=0)
			{
				j = k;
				get_block(A,block,n,m,i,j);
				get_block(X,blockE,n,m,j,t);
				Block_mult_add(Res,block,blockE,l,l,l,m);
			}
			pthread_mutex_lock(&m1);
			Disr_block(Res,a->rmax,m,l,l);
			pthread_mutex_unlock(&m1);
		}
		pthread_barrier_wait(a->barrier);
		if(id == 0)
		{
			for(int w  = 0;w < m;w++)
			{
				if(a->r0<a->rmax[w])
				       	a->r0 = a->rmax[w];
			}
		}
	}
	return;
}
double Norm_matrix(double*A,int n)
{
	int col,row;
	double r0=0,r1=0;
	for( col = 0; col < n; col++)
	{
		for( row = 0; row < n; row++)
		{
			r1 += fabs(A[row*n+col]);
		}
		r0 = r0 > r1 ? r0 : r1;
		r1 = 0;
	}
	return r0;
}
void Disr_block(double*Res,double*rmax,int m,int m1,int m2)
{
	int row,col;
	double r1=0;
	for( col = 0;col<m1;col++)
	{
		for( row = 0;row<m2;row++)
		{

			r1+=fabs(Res[row*m+col]);
		}
		rmax[col]+=r1;
		r1 = 0;
	}
}
