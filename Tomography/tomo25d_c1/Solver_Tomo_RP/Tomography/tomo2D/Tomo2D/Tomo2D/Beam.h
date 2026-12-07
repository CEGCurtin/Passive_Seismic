// Beam.h: interface for the CBeam class.
//
//////////////////////////////////////////////////////////////////////

#if !defined(AFX_BEAM_H__16FD5F55_DEB6_466D_A064_82ED367A9498__INCLUDED_)
#define AFX_BEAM_H__16FD5F55_DEB6_466D_A064_82ED367A9498__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000

class CBeam  
{
public:
	bool live;
	bool GetMem(long n);
	double sou_x, sou_y, rec_x, rec_y;
	double * l;
	double * t;
	double L;
	double T;
	long ncells;
	CBeam();
	virtual ~CBeam();

private:
	void FreeMem();
};

#endif // !defined(AFX_BEAM_H__16FD5F55_DEB6_466D_A064_82ED367A9498__INCLUDED_)
