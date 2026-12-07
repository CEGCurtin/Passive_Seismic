// Pick.cpp: implementation of the CPick class.
//
//////////////////////////////////////////////////////////////////////

//#include "stdafx.h"
#include "Pick.h"
#include <math.h>

//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////

CPick::CPick()
{
	sou_x = NULL;
	sou_y = NULL;
	rec_x = NULL;
	rec_y = NULL;
	T = NULL;
	L = NULL;
	A = NULL;
	dT = NULL;
}

CPick::CPick(CPick * copy)
{
	sou_x = NULL;
	sou_y = NULL;
	rec_x = NULL;
	rec_y = NULL;
	T = NULL;
	L = NULL;
	A = NULL;
	dT = NULL;
	this->GetMem(copy->n);
	long i;
	for (i = 0; i < n; i++)
	{
		A[i] = copy->A[i];
		L[i] = copy->L[i];
		T[i] = copy->T[i];
		rec_x[i] = copy->rec_x[i];
		rec_y[i] = copy->rec_y[i];
		sou_x[i] = copy->sou_x[i];
		sou_y[i] = copy->sou_y[i];
		dT[i] = copy->dT[i];
	};

};

CPick::~CPick()
{
	this->FreeMem();
}

bool CPick::GetMem(long nn)
{
	this->FreeMem();
	this->n = nn;

	sou_x = (float *) malloc(n * sizeof(float));
	memset(sou_x,0,sizeof(float)*n);
	sou_y = (float *) malloc(n * sizeof(float));
	memset(sou_y,0,sizeof(float)*n);
	rec_x = (float *) malloc(n * sizeof(float));
	memset(rec_x,0,sizeof(float)*n);
	rec_y = (float *) malloc(n * sizeof(float));
	memset(rec_y,0,sizeof(float)*n);
	T = (float *) malloc(n * sizeof(float));
	memset(T,0,sizeof(float)*n);
	L = (float *) malloc(n * sizeof(float));
	memset(L,0,sizeof(float)*n);
	A = (float *) malloc(n * sizeof(float));
	memset(A,0,sizeof(float)*n);
	dT = (float *) malloc(n * sizeof(float));
	memset(dT,0,sizeof(float)*n);

	return true;
}

void CPick::FreeMem()
{
	if (sou_x != NULL) free (sou_x);
	if (sou_y != NULL) free (sou_y);
	if (rec_x != NULL) free (rec_x);
	if (rec_y != NULL) free (rec_y);
	if (T != NULL) free (T);
	if (A != NULL) free (A);
	if (L != NULL) free (L);
	if (dT != NULL) free (dT);

	dT = L = T = A = sou_x = sou_y = rec_x = rec_y = NULL;


}

bool CPick::ReadFromFile(const char *name)
{
	FILE * f;
	if ((f = fopen(name,"rt"))==NULL) return false;
	
	long count = 0;
	char buf[1024];

	if (fgets(buf,1024,f) == NULL)
	{
		fclose(f);
		return false;
	};
	float tmp = 0;
	while(!feof(f))
	{
		if (fgets(buf,1024,f) != NULL)
		{
			if (sscanf(buf,"%f",&tmp)>0)
			{
				count ++;
			}
		}
	};

	fseek(f,0,SEEK_SET);
	
	this->GetMem(count);

	fgets(buf,1024,f);
	count = 0;
	while(!feof(f))
	{
		if (fgets(buf,1024,f) != NULL)
		{
			if (sscanf(buf,"%f %f %f %f %f",&sou_x[count],&sou_y[count],&rec_x[count],&rec_y[count],&T[count])==5)
			{
				count ++;
				L[count - 1] = (float) sqrt((rec_x[count - 1] - sou_x[count - 1])*(rec_x[count - 1] - sou_x[count - 1]) + (rec_y[count - 1] - sou_y[count - 1])*(rec_y[count - 1] - sou_y[count - 1]));
			}
		}
	};

	fclose(f);
	return true;
}

bool CPick::WriteToFile(const char *name)
{
	if (this->sou_x == NULL) return false;

	FILE * f;
	if ((f = fopen(name,"wt"))==NULL) return false;
	
	fprintf(f,"SOU_X\tSOU_Y\tREC_X\tREC_Y\tT\tA\tL");

	for (long i = 0; i < this->n; i++)
		fprintf(f,"\n%4.2f\t%4.2f\t%4.2f\t%4.2f\t%4.2f\t%4.2f\t%4.2f",sou_x[i],sou_y[i],rec_x[i],rec_y[i],T[i],A[i],L[i]);
	
	fclose(f);
	return true;
}

float CPick::Std()
{
	long i;
	double s;
	s = 0;
	for (i = 0; i < this->n; i++) s+= dT[i];
	s = sqrt(s/n/((n > 1 ? n-1: 1)));
	return float(s);
}

void CPick::ReduceNumberOfEntries(long new_n)
{
	if (new_n >= n) return;

	long get_each = (long) ((double) n / fmax(new_n, 1) - 0.5);
	if (get_each == 1) return;

	long n2 = fmax(new_n, 1);


	float * _sou_x = (float *) malloc(sizeof(float) * n2);
	float * _sou_y = (float *) malloc(sizeof(float) * n2);
	float * _rec_x = (float *) malloc(sizeof(float) * n2);
	float * _rec_y = (float *) malloc(sizeof(float) * n2);
	float * _T = (float *) malloc(sizeof(float) * n2); //times
	float * _A = (float *) malloc(sizeof(float) * n2); //amplitudes
	float * _dT = (float *) malloc(sizeof(float) * n2); //dt
	float * _L = (float *) malloc(sizeof(float) * n2); //Lengths

	for (long i = 0; i < fmax(new_n, 1); i++)
	{
		_sou_x[i] = sou_x[i * get_each];
		_sou_y[i] = sou_y[i * get_each];
		_rec_x[i] = rec_x[i * get_each];
		_rec_y[i] = rec_y[i * get_each];
		_T[i] = T[i * get_each];
		_dT[i] = dT[i * get_each];
		_L[i] = L[i * get_each];
		_A[i] = A[i * get_each];
	};
	GetMem(n2);
	
	memcpy(sou_x,_sou_x,sizeof(float) * n2);
	memcpy(sou_y,_sou_y,sizeof(float) * n2);
	memcpy(rec_x,_rec_x,sizeof(float) * n2);
	memcpy(rec_y,_rec_y,sizeof(float) * n2);
	memcpy(A,_A,sizeof(float) * n2);
	memcpy(L,_L,sizeof(float) * n2);
	memcpy(T,_T,sizeof(float) * n2);
	memcpy(dT,_dT,sizeof(float) * n2);
	free(_sou_x);
	free(_sou_y);
	free(_rec_x);
	free(_rec_y);
	free(_T);
	free(_A);
	free(_L);
	free(_dT);
}
