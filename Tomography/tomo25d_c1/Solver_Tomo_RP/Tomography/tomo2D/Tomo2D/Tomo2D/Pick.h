// Pick.h: interface for the CPick class.
//
//////////////////////////////////////////////////////////////////////

#if !defined(AFX_PICK_H__D30FB58D_9107_42CF_873B_1D7609C44AFD__INCLUDED_)
#define AFX_PICK_H__D30FB58D_9107_42CF_873B_1D7609C44AFD__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000

#include <stdlib.h>
#include <memory.h>
#include <stdio.h>
#include <math.h>

class CPick  
{
public:
	void ReduceNumberOfEntries(long new_n);
	float Std();
	bool WriteToFile(const char * name);
	bool ReadFromFile(const char * name);
	void FreeMem();
	bool GetMem(long nn);
	long n;
	float * sou_x;
	float * sou_y;
	float * rec_x;
	float * rec_y;
	float * T; //times
	float * A; //amplitudes
	float * dT; //dt
	float * L; //Lengths
	CPick();
	CPick(CPick * copy);
	virtual ~CPick();

};

#endif // !defined(AFX_PICK_H__D30FB58D_9107_42CF_873B_1D7609C44AFD__INCLUDED_)
