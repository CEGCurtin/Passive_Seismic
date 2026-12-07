// GrdFiles.cpp: implementation of the CGrdFiles class.
//
//////////////////////////////////////////////////////////////////////

//#include "stdafx.h"
#include "GrdFiles.h"
#include <fstream>
#include <stdio.h>
#include <string.h>
//#include <malloc>
#include <stdlib.h>
#include <math.h>
#ifdef _DEBUG
#undef THIS_FILE
static char THIS_FILE[]=__FILE__;
#define new DEBUG_NEW
#endif

//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////

CGrdFiles::CGrdFiles()
{
	this->x = NULL;
}

CGrdFiles::~CGrdFiles()
{
	if (this->x != NULL) this->FreeMem();	
}

bool CGrdFiles::ReadFile(const char *filename)
{
	FILE * f;
	f=fopen(filename,"rb"); 
	if (f==NULL) 
	{
		//MessageBox(NULL,"Error opening GRD File",NULL,MB_OK);
		return false;
	}
	
	fread(this->type,sizeof(char),4,f);
	this->type[4]='\0';
	//printf("Type is:\n%s\n",this->type);

	if (strcmp(this->type,"DSBB")==0) this->BINARY=true; else if (strcmp(this->type,"DSAA")==0) this->BINARY=false; else return false;
	int i=0;
	int j=0;
	if (strcmp(this->type,"DSBB")==0)
	{
		fread(&this->nx,sizeof(short),1,f);
		fread(&this->nz,sizeof(short),1,f);
		//printf("%d\t%d\n",this->nx,this->nz);
		fread(&this->xlo,sizeof(double),1,f);
		fread(&this->xhi,sizeof(double),1,f);
		fread(&this->zlo,sizeof(double),1,f);
		fread(&this->zhi,sizeof(double),1,f);
		fread(&this->alo,sizeof(double),1,f);
		fread(&this->ahi,sizeof(double),1,f);
		//printf("%8.3f\t%8.3f\n",this->xlo,this->xhi);
		this->GetMem();
		for (j=0;j<this->nz;j++)
			for (i=0; i<this->nx;i++)
			{
				fread(&this->x[i].z[j],sizeof(float),1,f);
				if (!((ferror(f)==0)&(feof(f)==0)))
				{
//					MessageBox(NULL,"Error loading binary data from GRD file",NULL,MB_OK);
					this->FreeMem();
					return false;
				};
			};
		
	};
	fclose(f);

	if (strcmp(this->type,"DSAA")==0)
	{
        std::fstream file_in;
		file_in.open(filename,std::ios::in);


		file_in >> this->type;

		file_in>>this->nx;
		file_in>>this->nz;

		//printf("%d %d\n",this->nx,this->nz);

		file_in>>this->xlo;
		file_in>>this->xhi;

		file_in>>this->zlo;
		file_in>>this->zhi;

		file_in>>this->alo;
		file_in>>this->ahi;

		this->GetMem();
		double tt;
		
		for (j=0;j<this->nz;j++)
		{
			for (i=0; i<this->nx;i++)
			{

				file_in >> tt;
				this->x[i].z[j]=(float)tt;
				if (!((ferror(f)==0)&(feof(f)==0)))
				{
//					MessageBox(NULL,"Error loading ASCII data from GRD file",NULL,MB_OK);
					this->FreeMem();
					return false;
				};
				
				
			};
		}

		file_in.close();	
	};
	
	return true;
}



bool CGrdFiles::GetMem()
{
	this->x=(DATAROW *)malloc(this->nx*sizeof(DATAROW));
	if (this->x==NULL)
	{
		return false;
	}
	for (int i=0;i<this->nx;i++)
	{
		this->x[i].z=(float *)malloc(this->nz*sizeof(float));
		if (this->x[i].z==NULL) 
		{
			this->FreeMem();
			return false;
		};
		memset(this->x[i].z,0,this->nz*sizeof(float));
	};
	return true;

}

bool CGrdFiles::FreeMem()
{
	if (this->x!=NULL)
	{
		for (int i=0;i<this->nx;i++) free(this->x[i].z);
		free(this->x);
		this->x=NULL;
		return true;
	}
	return false;
}

void CGrdFiles::WriteFile(const char *filename)
{
	std::ofstream file_out;

    file_out.open(filename,std::ios::binary);
    //file_out.setmode(std::basic_fstream<char, std::basic_fstream<char, char_traits<char> >::binary);

	file_out<<"DSBB";
	file_out.write((const char *)&this->nx,sizeof(unsigned short));
	file_out.write((const char *)&this->nz,sizeof(unsigned short));
	file_out.write((const char *)&this->xlo,sizeof(double));
	file_out.write((const char *)&this->xhi,sizeof(double));
	file_out.write((const char *)&this->zlo,sizeof(double));
	file_out.write((const char *)&this->zhi,sizeof(double));

	double a_min, a_max;
	a_min=this->x[0].z[0]; a_max=this->x[0].z[0];
	int i,j;
	for (i=0;i<this->nx;i++)
		for (j=0;j<this->nz;j++)
		{
			a_max=fmax(this->x[i].z[j],a_max);
			a_min=fmin(this->x[i].z[j],a_min);
		};
	this->alo=a_min;
	this->ahi=a_max;
	file_out.write((const char *)&this->alo,sizeof(double));
	file_out.write((const char *)&this->ahi,sizeof(double));
	
	for (j=0;j<this->nz;j++)
		for (i=0;i<this->nx;i++)
			file_out.write((const char *)&this->x[i].z[j],sizeof(float));
	file_out.close();
}
