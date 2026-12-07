// Grid.h: interface for the CGrid class.
//
//////////////////////////////////////////////////////////////////////

#if !defined(AFX_GRID_H__1E914DC6_3C3C_42E5_8F87_6CAE798E6A9F__INCLUDED_)
#define AFX_GRID_H__1E914DC6_3C3C_42E5_8F87_6CAE798E6A9F__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000
#include "GrdFiles.h"
#include <stdlib.h>
#include <memory.h>
//#include <fstream>
#include <stdio.h>
#include <string.h>

class CGrid  
{
public:
	bool FastWriteDSBB(const char * name);
	inline void SetVal(long i, long j, float Val);
	inline float GetVal(long i, long j);
	void FreeMem();
	bool GetMem(long nnx, long nny);
	bool GetMem();
	bool FastReadDSBB(const char * name);
	float * d;
	bool ReadFromFile(const char * name);
	double dx, dy;
	long nx,ny;
	double start_x, start_y;
	CGrid();
	virtual ~CGrid();
};

#endif // !defined(AFX_GRID_H__1E914DC6_3C3C_42E5_8F87_6CAE798E6A9F__INCLUDED_)
