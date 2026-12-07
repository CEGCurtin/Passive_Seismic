// Grid.cpp: implementation of the CGrid class.
//
//////////////////////////////////////////////////////////////////////

//#include "stdafx.h"
#include "Grid.h"


//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////

CGrid::CGrid()
{
	d = NULL;
}

CGrid::~CGrid()
{
	if (this->d != NULL) free (d);
}


bool CGrid::ReadFromFile(const char *name)
{
	CGrdFiles * grd = (CGrdFiles *) new CGrdFiles();
	/*if (!grd->ReadFile(name))
	{
		delete grd;
		return false;
	}*/
    
    if (!this->FastReadDSBB(name))
    {
        delete grd;
        return false;
    }

	/*this->nx = grd->nx;
	this->ny = grd->nz;
	
	this->start_x = grd->xlo;
	this->start_y = grd->zlo;

	this->dx = (grd->xhi - grd->xlo) / float(nx);
	this->dy = (grd->zhi - grd->zlo) / float(ny);
	this->d = (float *) malloc (nx * ny * sizeof (float));

	memset(d, 0, nx * ny * sizeof(float));

	for (long i = 0; i < nx; i++)
		for (long j = 0; j < ny; j++) d[i + nx * j] = grd->x[i].z[j];
	delete grd;*/
	return true;
}



bool CGrid::FastReadDSBB(const char *name)
{
	FILE * f;
	f=fopen(name,"rb"); 
	if (f==NULL) 
	{
		return false;
	}
	char type[5];
	fread(type,sizeof(char),4,f);
	type[4]='\0';

	if (strcmp(type,"DSBB")!=0) return false;
/*			fread(&this->nx,sizeof(short),1,f);
		fread(&this->nz,sizeof(short),1,f);
		//printf("%d\t%d\n",this->nx,this->nz);
		fread(&this->xlo,sizeof(double),1,f);
		fread(&this->xhi,sizeof(double),1,f);
		fread(&this->zlo,sizeof(double),1,f);
		fread(&this->zhi,sizeof(double),1,f);
		fread(&this->alo,sizeof(double),1,f);
		fread(&this->ahi,sizeof(double),1,f);
*/
	short sh;
	double xlo, xhi, ylo, yhi;
	
	fread(&sh,sizeof(short),1,f);
	nx = sh;
	fread(&sh,sizeof(short),1,f);
	ny = sh;
	fread(&xlo,sizeof(double),1,f);
	fread(&xhi,sizeof(double),1,f);
	fread(&ylo,sizeof(double),1,f);
	fread(&yhi,sizeof(double),1,f);
	start_x = xlo;
	start_y = ylo;
	dx = double((xhi - xlo) / float(nx));
	dy = double((yhi - ylo) / float(ny));

	fread(&ylo,sizeof(double),1,f);
	fread(&yhi,sizeof(double),1,f);

	this->d = (float *) malloc (nx * ny * sizeof (float));
	memset(d, 0, nx * ny * sizeof(float));

//	long i,j;
//	for (j = 0; j < ny; j++)
//		for (i = 0; i < nx; i++)
//	fread(d, 1, sizeof(float), f);
	fread(d, nx * ny * sizeof(float), 1, f);

	fclose(f);

	//return true;
	

	return true;
}

bool CGrid::GetMem(long nnx, long nny)
{
	this->FreeMem();
	this->nx = nnx;
	this->ny = nny;
	this->d = (float *) malloc (nx * ny *sizeof(float));
	memset(d, 0, nx * ny * sizeof(float));
	return true;
}


void CGrid::FreeMem()
{
	if (this->d != NULL)
	{
		free(d);
		d = NULL;
		nx = 0;
		ny = 0;
		start_x = 0;
		start_y = 0;
		dx = 0;
		dy = 0;
	}
}

bool CGrid::GetMem()
{
	if (d != NULL) free(d);
	this->d = (float *) malloc (nx * ny *sizeof(float));
	memset(d, 0, nx * ny * sizeof(float));
	return true;
}

inline float CGrid::GetVal(long i, long j)
{
	return (this->d[i + j * nx]);
}

inline void CGrid::SetVal(long i, long j, float Val)
{
	this->d[i + nx * j] = Val;
}

bool CGrid::FastWriteDSBB(const char *name)
{
	FILE * f;
	f=fopen(name,"wb"); 
	if (f==NULL) 
	{
		return false;
	}
	char type[5] = "DSBB";

	fwrite(type,4,1,f);

	short sh;
	double xlo, xhi, ylo, yhi, alo, ahi;

	alo = this->d[0];
	ahi = this->d[0];
	long nn = nx*ny;
	for (long i = 0; i < nn; i++)
	{
		if (d[i] > ahi) ahi = d[i];
		if (d[i] < alo) alo = d[i];
	}
	
	sh =(short) nx;
	fwrite(&sh,sizeof(short),1,f);
	sh =(short) ny;
	fwrite(&sh,sizeof(short),1,f);
	xlo = start_x;
	xhi = start_x + nx * dx;
	fwrite(&xlo,sizeof(double),1,f);
	fwrite(&xhi,sizeof(double),1,f);

	ylo = start_y;
	yhi = start_y + ny * dy;
	fwrite(&ylo,sizeof(double),1,f);
	fwrite(&yhi,sizeof(double),1,f);
	
	fwrite(&alo,sizeof(double),1,f);
	fwrite(&ahi,sizeof(double),1,f);

	fwrite(this->d,nn * sizeof(float),1,f);

	fclose (f);
/*	fread(&sh,sizeof(short),1,f);
	nx = sh;
	fread(&sh,sizeof(short),1,f);
	ny = sh;
	fread(&xlo,sizeof(double),1,f);
	fread(&xhi,sizeof(double),1,f);
	fread(&ylo,sizeof(double),1,f);
	fread(&yhi,sizeof(double),1,f);
	dx = double((xhi - xlo) / float(nx));
	start_x = xlo;
	start_y = ylo;
	fread(&ylo,sizeof(double),1,f);
	fread(&yhi,sizeof(double),1,f);
*/
	return true;
}
