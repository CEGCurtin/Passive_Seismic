// Tomo.h: interface for the CTomo class.
//
//////////////////////////////////////////////////////////////////////

#if !defined(AFX_TOMO_H__51BEB548_CA53_4169_8564_57713FD178EC__INCLUDED_)
#define AFX_TOMO_H__51BEB548_CA53_4169_8564_57713FD178EC__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000

#include "Grid.h"
#include "Beam.h"
#include <math.h>
#include "c_func.h"
#include "Pick.h"
#define TRESHOLD 1e7;
//#include <mkl.h>

class CTomo  
{
public:
	bool mode;
	bool Main_direct_Att(const char *pick_file, const char *att_file, const char *res);
	bool Main_direct(const char *pick_file, const char *vel_file, const char *res);
	void Invert_LAPACK();
	double max_beams_to_cells_ratio;
	double StdError();
	bool Main(const char *pick_file, const char *vel_file, const char *milk, const char *res, double max_v_change, double tol, long max_number_of_beams);
	double max_vel_change;
	double tolerance;
	void results();
	void invert();
	void compact_matrix();
	void renum();
	void direct_problem();
	bool beam_time_bln(CBeam * ray);
	void have_no_milk();
	bool get_milk_from_file(const char * name);
	bool get_velocity_from_file(const char * name);
	long get_cell_number(double x, double y);
	bool beam_leng(CBeam * ray);
	void cell_coords(long i, long j, double * x0, double * y0, double * x1, double * y1);
	double distance_in_cell(double x0, double y0, double x1, double y1, double s_x, double s_y, double r_x, double r_y);
	bool in_cell(double x0, double y0, double x1, double y1, double x, double y);
	bool between_h(double x, double a, double b);
	bool between(double x, double a, double b);
	void swp(double * a, double * b);
	bool crosspoint(double x0, double y0, double x1,double y1, double _x0, double _y0, double _x1,double _y1, double * x_point, double * y_point);
	bool linefit(double x0, double y0, double x1, double y1, double * a, double * b, double * c);
	double dist(double x0, double y0, double x1, double y1);
	CGrid * vel;
	CGrid * main_matrix;
	CGrid * small_matrix;
	unsigned short * live_cell;
	unsigned short * live_beams;
	CPick * pck;
	bool * is_milk;
	double dx, dy;
	long nx, ny;
	long lsn, lbn;
	double start_x;
	double start_y;
	CTomo();
	virtual ~CTomo();

protected:
	void FreeMem();
	void direct_problem4direct_att();
	void direct_problem4direct();

};

#endif // !defined(AFX_TOMO_H__51BEB548_CA53_4169_8564_57713FD178EC__INCLUDED_)
