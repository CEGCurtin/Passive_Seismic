// Beam.cpp: implementation of the CBeam class.
//
//////////////////////////////////////////////////////////////////////

//#include "stdafx.h"
#include "Beam.h"
#include <stdlib.h>

//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////

CBeam::CBeam()
{
	l = NULL;
	t = NULL;

}

CBeam::~CBeam()
{
	this->FreeMem();
}


bool CBeam::GetMem(long n)
{
	this->FreeMem();
	l = (double *) malloc (n * sizeof(double));
	t = (double *) malloc (n * sizeof(double));
	for (long i = 0; i < n; i++)
	{
		l[i] = -1;
		t[i] = -1;
	};
	ncells = n;
	return true;
}

void CBeam::FreeMem()
{
	if (l != NULL) free (l);
	if (t != NULL) free (t);
	l = NULL;
	t = NULL;
}
