#ifndef HEADER
#define HEADER
#include<cstdio>
#include<mutex>
#include<fstream>
#include<string>
#include<chrono>
#include<cmath>
#include <fenv.h>
#include <string>
#include<pthread.h>
#include<time.h>
#include <unistd.h>
#include <sched.h>
#include <sys/resource.h>
#include <sys/sysinfo.h>
#include <sys/time.h>
#include <cstring>
class Args{	
public:
	double *A = nullptr;
	double *X = nullptr;
	double *rmax = nullptr;
	int n = 0;
	int m =0;
	int p =0;
	int k = 0;
	int r = 0;
	double t_solve_k =0; // время работы каждого потока(в том числе и выч невязки)
	double t_solve = 0; // общее время вычмсление решения
	double t_nev = 0; // время вычисления невязки
	double r1 = -1;
	double r2 = -1;
	double r0 = 0.0;
	std::string name = "";
	int s = 0;
	double eps = 0;
	double err = 0;
	pthread_barrier_t* barrier;
	Args() = default;
	Args(const Args&) = delete;
	Args(Args&&) = default;
	Args& operator =(const Args*) = delete;
	Args& operator = (Args&&) = default;
	~Args()
	{
		n = 0;
        	m =0;
        	p =0;
        	k = 0;
        	t_solve =0;
		t_nev = 0;
		eps = 0;
		err= 0;
        	s = 0;
		r1 = 0;
		r0 = 0.0;
		r2 = 0;
	}
};
int feenableexcept(int excepts);
int fedisableexcept(int excepts);
int fegetexcept(void);

double get_full_time();
double get_cpu_time();
void reduce_sum(int p, double *a=nullptr, int n = 0);
void* thread_fun(void*pa);

void Ainit(double*, int,int, int, int,int);
int Read_array(double* A, int n,const  std::string& name);
double f(int i,int j,int n,int s);


void Block_mult_add(double* Result, double* Block_A, double* Block_B, int row_A, int col_B, int col_row, const int m);
int Rotation(Args*,double*, double*,int,int,int,int,double, double*, double*, double*, double*, double*, double*,double,double*, double*, double*, double*);

void mul_rotate2(double*block, double*blockE, double*blockC, double*blockCE, int m1, int m2, int j, double*rcos, double*rsin, int l, int k);
void Xmul_rotate2(double*blockE,double*blockCE, int m1, int m2, int j, double*rcos, double*rsin, int l, int k);
int mul_fill_rotate(double*block, double*blockE, int m,int m2, double*rcos, double*rsin, double eps, double Anorm);
void mul_rotate(double*block, double*blockE, int m, int j, double*rcos, double*rsin, int l, int k);
void Xmul_rotate(double*blockE, int m,int m1, int j, double*rcos, double*rsin, int l, int k);
int mul_fill_rotate2(double*block, double*blockE, double*blockC, double*blockCE, int m1, int m2, double*rcos, double*rsin, double eps, double Anorm);

void Print_matrix(int, int, int, double*);

void get_block(double *, double *, int, int, int, int);
void put_block(double *, double *, int, int, int, int);

void Disr_block(double*Res,double*rmax,int m,int m1,int m2);
void Discrepancy(Args*a,double*A, double*X, int n,int m,int k,int p, double* block,double*blockE,double* Res);
double Norm_matrix(double*,int);

void Block_multiplication(double* Result, double* Block_A, double* Block_B,int row_A,int col_B,int col_row,const int m);
int Inverse(double*X,double*A,int n,int l,double Anorm,double eps);
void Block_mult_diff(double* Result, double* Block_A, double* Block_B, int row_A, int col_B,int col_row,const int m);
#endif
