// GrdFiles.h: interface for the CGrdFiles class.
//
//////////////////////////////////////////////////////////////////////

#if !defined(AFX_GRDFILES_H__41095207_49F3_4CE4_A493_801011832B3D__INCLUDED_)
#define AFX_GRDFILES_H__41095207_49F3_4CE4_A493_801011832B3D__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000

struct DATAROW
{
	float * z;
};

class CGrdFiles  
{
public:
	void WriteFile(const char * filename);
	bool FreeMem();
	bool GetMem();
	bool ReadFile(const char * filename);
	bool BINARY;
	unsigned short nx,nz;
	char type[5];
	double xlo,xhi;
	double zlo,zhi;
	double alo,ahi;
	DATAROW * x;
	CGrdFiles();
	virtual ~CGrdFiles();
};



#endif // !defined(AFX_GRDFILES_H__41095207_49F3_4CE4_A493_801011832B3D__INCLUDED_)
