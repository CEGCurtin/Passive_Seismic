// Tomo.cpp: implementation of the CTomo class.
//
//////////////////////////////////////////////////////////////////////

//#include "stdafx.h"
#include "Tomo.h"
#include "c_func.h"
#include <stdio.h>
#include <limits.h>
#include <lapacke.h>
#define SSPEED true
#define ATTENUATION false

#ifndef FLT_EPSILON
#define FLT_EPSILON 2e-7
#endif

#ifndef DBL_EPSILON
#define DBL_EPSILON 2e-7
#endif


#define DBL_EQ(x,y) (fabs(x - y) < FLT_EPSILON)





//////////////////////////////////////////////////////////////////////
// Construction/Destruction
//////////////////////////////////////////////////////////////////////

CTomo::CTomo()
{
	is_milk = NULL;
	vel = NULL;
	main_matrix = NULL;
	small_matrix = NULL;
	this->live_beams = NULL;
	this->live_cell = NULL;
	this->pck = NULL;
	this->tolerance = 40;
	this->max_vel_change = 0.8;
	mode = SSPEED;

}

CTomo::~CTomo()
{
	if (is_milk != NULL) free(is_milk);
	if (vel != NULL) delete (vel);
	if (this->main_matrix != NULL) delete main_matrix;
	if (this->small_matrix != NULL) delete small_matrix;
	if (this->pck != NULL) delete pck;

}

double CTomo::dist(double x0, double y0, double x1, double y1)
{
	return(sqrt((x0 - x1) * (x0 - x1) + (y0 - y1) * (y0 - y1)));
}

bool CTomo::linefit(double x0, double y0, double x1, double y1, double *a, double *b, double *c)
{
	/* if (x1=x2) and (z1=z2) then result:=false else begin
    if x1=x2 then begin
       a:=1; b:=0; c:=-a*x1;
    end else begin
       b:=1; a:=-(z1-z2)/(x1-x2); c:=-a*x1-b*z1;
    end;
  end;*/
	
	if (fabs(x1 - x0) < DBL_EPSILON && fabs(y1 - y0) < DBL_EPSILON) return false;
	if (DBL_EQ(x1,x0))
	{
		*a = 1.0;
		*b = 0;
		*c = - *a * x0;
	} else
	{
		*b = 1.0;
		*a = -(y0 - y1) / (x0 - x1);
		*c = - *a * x0 - *b * y0;
	};
	return true;
}

bool CTomo::crosspoint(double x0, double y0, double x1, double y1, double _x0, double _y0, double _x1, double _y1, double *x_point, double *y_point)
{
/*	  if not(linefit(x1,x2,z1,z2,a[1],b[1],c[1])) or not(linefit(_x1,_x2,_z1,_z2,a[2],b[2],c[2])) then begin
    result:=false; exit;
  end;
  if (a[1]=a[2]) and (a[1]=0) then begin result:=false; exit; end;
  if (a[1]<>0) and (a[2]<>0) then if b[1]/a[1]=b[2]/a[2] then begin result:=false; exit; end;

  det:=a[1]*b[2]-a[2]*b[1];

  det1:=-c[1]*b[2]+c[2]*b[1];
  x_point:=det1/det;

  det1:=-c[2]*a[1]+c[1]*a[2];
  z_point:=det1/det;
  result:=true;*/

	double a[2], b[2], c[2];
	if ((!(linefit(x0,y0,x1,y1,&a[0],&b[0],&c[0])))||(!(linefit(_x0,_y0,_x1,_y1,&a[1],&b[1],&c[1]))))
	
		return false;

	if (DBL_EQ(a[0],a[1]) && DBL_EQ(a[0],0.0)) return false;

	//if ((a[0] != 0) && (a[1] != 0))
	if ((!DBL_EQ(a[0],0.0)) && (!DBL_EQ(a[1],0)))
		if (DBL_EQ(b[0]/a[0],b[1] / a[1])) return false;

	double det  =  a[0]*b[1] - a[1] * b[0];
	double det1 = -c[0]*b[1] + c[1] * b[0];

	*x_point = det1 / det;

	det1 = -c[1]*a[0] + c[0]*a[1];

	*y_point = det1 / det;

	return true;
}

void CTomo::swp(double *a, double *b)
{
	double c = *a;
	*a = *b;
	*b = c;
}

bool CTomo::between(double x, double a, double b)
{
	if (((x >= a)&&(x <= b))||((x >= b)&&(x <= a))) return true;
	return false;
}

bool CTomo::between_h(double x, double a, double b)
{
	if (((x > a)&&(x < b))||((x > b)&&(x < a))) return true;
	return false;

}

bool CTomo::in_cell(double x0, double y0, double x1, double y1, double x, double y)
{
	if ((x <= x1) && (x <= x0)) return false;
	if ((x >= x1) && (x >= x0)) return false;
	if ((y <= y1) && (y <= y0)) return false;
	if ((y >= y1) && (y >= y0)) return false;
	return true;
}

//function distance_inside_of_cell(var cell_x1,cell_x2,cell_z1,cell_z2:double; s_x,s_z,r_x,r_z:double):double;

double CTomo::distance_in_cell(double x0, double y0, double x1, double y1, double s_x, double s_y, double r_x, double r_y)
{
	double c_points[2][2];
	short i = 0;
	double c_x, c_y;
	
	if (x0 > x1) swp(&x0,&x1);
	if (y0 > y1) swp(&y0,&y1);

	/*
	if (cell_x1=s_x) and (cell_x1=r_x) then cell_x1:=cell_x1+dx/100000;
	if (cell_x2=s_x) and (cell_x2=r_x) then cell_x2:=cell_x2+dx/100000;
	if (cell_z1=s_z) and (cell_z1=r_z) then cell_z1:=cell_z1+dz/100000;
	if (cell_z2=s_z) and (cell_z2=r_z) then cell_z2:=cell_z2+dz/100000;

	*/
	
	if (DBL_EQ(x0,s_x) && DBL_EQ(x0,r_x)) x0 += dx / TRESHOLD;
	if (DBL_EQ(x1,s_x) && DBL_EQ(x1,r_x)) x1 += dx / TRESHOLD;
	if (DBL_EQ(y0,s_y) && DBL_EQ(y0,r_y)) y0 += dy / TRESHOLD;
	if (DBL_EQ(y1,s_y) && DBL_EQ(y1,r_y)) y1 += dy / TRESHOLD;
/*
  if (max(s_x,r_x)<=cell_x1) or (min(s_x,r_x)>=cell_x2) then exit;
  if (max(s_z,r_z)<=cell_z1) or (min(s_z,r_z)>=cell_z2) then exit;
*/

	if ((fmax(s_x,r_x) <= x0)||(fmin(s_x,r_x) >= x1)) {
		return -9999;
	}
	if ((fmax(s_y,r_y) <= y0)||(fmin(s_y,r_y) >= y1)) {
		return -9999;
	}

	if (in_cell(x0,y0,x1,y1,s_x,s_y) && in_cell(x0,y0,x1,y1,r_x,r_y))
	{
		return dist(s_x,s_y,r_x,r_y);
	};

	//bottom
	/*
	if crosspoint(cell_x1,cell_x2,cell_z1,cell_z1,s_x,r_x,s_z,r_z,c_x,c_z) then
    if between(c_x,cell_x1,cell_x2) then begin
                        inc(i); c_points[i,1]:=c_x; c_points[i,2]:=c_z;
    end;
	*/
	if (crosspoint(x0,y0,x1,y0,s_x,s_y,r_x,r_y,&c_x,&c_y))
		if (between(c_x,x0,x1))
		{
			i++;
			c_points[i-1][0] = c_x;
			c_points[i-1][1] = c_y;
		}

	//top
	/*
	 if crosspoint(cell_x1,cell_x2,cell_z2,cell_z2,s_x,r_x,s_z,r_z,c_x,c_z) then
    if between(c_x,cell_x1,cell_x2) then begin
      if (i<2) then begin inc(i); c_points[i,1]:=c_x; c_points[i,2]:=c_z; end;
    end;
  if (dist(c_points[1,1],c_points[1,2],c_points[2,1],c_points[2,2])<min(dx,dz)/10e5) and (i=2) then dec(i);
	*/

	if (crosspoint(x0,y1,x1,y1,s_x,s_y,r_x,r_y,&c_x,&c_y))
		if (between(c_x,x0,x1))
			if (i < 2) 
			{
				i++;
				c_points[i-1][0] = c_x;
				c_points[i-1][1] = c_y;
			};
	if ((i==2)&&(fmax(fabs(c_points[0][0] - c_points[1][0]),fabs(c_points[0][1] - c_points[1][1])) < fmin(dx,dy) / 1e6)) i--;
	
	//left
	if (crosspoint(x0,y0,x0,y1,s_x,s_y,r_x,r_y,&c_x,&c_y))
		if (between(c_y,y0,y1))
			if (i < 2) 
			{
				i++;
				c_points[i-1][0] = c_x;
				c_points[i-1][1] = c_y;
			};
	if ((i==2)&&(fmax(fabs(c_points[0][0] - c_points[1][0]),fabs(c_points[0][1] - c_points[1][1])) < fmin(dx,dy) / 1e6)) i--;
	
	//right
	if (crosspoint(x1,y0,x1,y1,s_x,s_y,r_x,r_y,&c_x,&c_y))
		if (between(c_y,y0,y1))
			if (i < 2) 
			{
				i++;
				c_points[i-1][0] = c_x;
				c_points[i-1][1] = c_y;
			};
	if ((i==2)&&(fmax(fabs(c_points[0][0] - c_points[1][0]),fabs(c_points[0][1] - c_points[1][1])) < fmin(dx,dy) / 1e6)) i--;

/*
  if in_cell(cell_x1,cell_x2,cell_z1,cell_z2,s_x,s_z) then
    if (between(c_points[1,1],s_x,r_x)) and between(c_points[1,2],s_z,r_z) then begin
      c_points[2,1]:=s_x; c_points[2,2]:=s_z;
    end else begin
      c_points[1,1]:=s_x; c_points[1,2]:=s_z;
    end;
*/
	if (in_cell(x0,y0,x1,y1,s_x,s_y))
		if ((between(c_points[0][0],s_x,r_x)&&(between(c_points[0][1],s_y,r_y))))
		{
			c_points[1][0] = s_x;
			c_points[1][1] = s_y;
		} else
		{
			c_points[0][0] = s_x;
			c_points[0][1] = s_y;
		}

	if (in_cell(x0,y0,x1,y1,r_x,r_y))
		if ((between(c_points[0][0],s_x,r_x)&&(between(c_points[0][1],s_y,r_y))))
		{
			c_points[1][0] = r_x;
			c_points[1][1] = r_y;
		} else
		{
			c_points[0][0] = r_x;
			c_points[0][1] = r_y;
		}

	if (i==2) {
		return dist(c_points[0][0],c_points[0][1],c_points[1][0],c_points[1][1]);
	}

	return -9999;
}

void CTomo::cell_coords(long i, long j, double *x0, double *y0, double *x1, double *y1)
{
	*x0 = start_x + i * dx;
	*x1 = start_x + (i+1) * dx;
	*y0 = start_y + j * dy;
	*y1 = start_y + (j+1) * dy;
}


bool CTomo::beam_leng(CBeam *ray)
{
	ray->L = 0;
	if (ray->ncells != nx * ny) return false;
	
	long i;
	for (i = 0; i < ray->ncells; i++) 
	{
		ray->l[i] = -9999;
		ray->t[i] = -9999;
	};

	double ray_dx = - ray->sou_x + ray->rec_x;
	double ray_dy = - ray->sou_y + ray->rec_y;

	double length = sqrt (ray_dx * ray_dx + ray_dy * ray_dy);
	
	long nreal = long(length / dx * 2 + 1);
/*	
	long ncx_start = get_cell_number(ray->sou_x, ray->sou_y);
	long ncx_end = get_cell_number(ray->rec_x, ray->rec_y);
	
	long ncy_start = get_cell_number(ray->sou_y, ray->sou_y);
	long ncy_end = get_cell_number(ray->rec_y, ray->rec_y);*/

	double cx, cy, x0, x1, y0, y1;
	double ddx = ray_dx / nreal;
	double ddy = ray_dy / nreal;
	long ncell, m, n;
	long cells[9];

	for (i = 0; i < nreal; i++)
	{
		cx = ray->sou_x + ddx * i;
		cy = ray->sou_y + ddy * i;
		
		ncell = get_cell_number(cx, cy);
		if (ncell >= 0)
		{
			cells[0] = ncell - 1 - nx;
			cells[1] = ncell + 0 - nx;
			cells[2] = ncell + 1 - nx;

			cells[3] = ncell - 1;
			cells[4] = ncell + 0;
			cells[5] = ncell + 1;

			cells[6] = ncell - 1 + nx;
			cells[7] = ncell + 0 + nx;
			cells[8] = ncell + 1 + nx;


			for (long j = 0; j < 9; j ++)
			{
				ncell = -1;
				if ((cells[j] >=0) && (cells[j] < ray->ncells)) ncell = cells[j];
				if (ncell> 0) if (ray->l[ncell] < 0)
				{
					m = long(fmod(ncell, nx));
					n = long(ncell / nx);
					//cell_coords(m,n, &x0, &y0, &x1, &y1);
					x0 = start_x + m * dx;
					x1 = x0 + dx;
					y0 = start_y + n * dy;
					y1 = y0 + dy;

					ray->l[ncell] = distance_in_cell(x0,y0,x1,y1,ray->sou_x, ray->sou_y, ray->rec_x, ray->rec_y);
					if (ray->l[ncell] > 0) ray->L += ray->l[ncell];
				}
			};
		};
	};

	if (fabs(ray->L - length) > dx/5)
	{
		printf("\nWarning! Low precision!\n");
		
	}
	return true;
}

long CTomo::get_cell_number(double x, double y)
{
	double _x = x - start_x;
	double _y = y - start_y;

	if ((_x < 0)||(_y < 0))	return -1;

	long ncx = long (_x / dx);
	long ncy = long (_y / dy);

	if ((ncx >= nx) ||(ncy >= ny)) return -1;

	return ncx + nx * ncy;
}

bool CTomo::get_velocity_from_file(const char *name)
{
	if (this->vel != NULL) delete vel;

	this->vel = (CGrid *) new CGrid();

	if (!vel->ReadFromFile(name))
	{
		delete vel;
		vel = NULL;
		return false;
	};

	start_x = vel->start_x;
	start_y = vel->start_y;
	dx = vel->dx;
	dy = vel->dy;
	nx = vel->nx;
	ny = vel->ny;
	return true;
}

bool CTomo::get_milk_from_file(const char *name)
{
	CGrid * mlk = (CGrid *) new CGrid;

	if (!mlk->ReadFromFile(name)) 
	{
		delete mlk;
		return false;
	};

	if ((mlk->nx!=nx)||(mlk->ny!=ny)) 
	{
		delete mlk;
		return false;
	};
	
	if (is_milk != NULL) free(is_milk);
	is_milk = (bool *) malloc (nx * ny * sizeof(bool));

	for (long i = 0; i < nx; i++)
		for (long j = 0; j < ny; j++)
		{
			is_milk[i+nx*j] = ((mlk->d[i+nx*j] > 0) && (mlk->d[i+nx*j] < 1e10) ? false : true);	
		};

	delete mlk;

/*	for (long g = 0; g < nx*ny; g++)
	{
		if (is_milk[g])
		{
			CF_Notify("M");
		};
	};
*/	//CF_Notify("!");
	return true;
}

void CTomo::have_no_milk()
{
	if (is_milk != NULL) free(is_milk);
	is_milk = (bool *) malloc (nx * ny * sizeof(bool));
	for (long i = 0; i < nx; i++)
		for (long j = 0; j < ny; j++)
		{
			is_milk[i+nx*j] = false;	
		};

}

bool CTomo::beam_time_bln(CBeam *ray)
{
	ray->L = 0;
	ray->T = 0;
	ray->live = false;

	if (ray->ncells != nx * ny) return false;
	
	long i;
	for (i = 0; i < ray->ncells; i++) 
	{
		ray->l[i] = -9999;
		ray->t[i] = -9999;
	};

	double ray_dx = - ray->sou_x + ray->rec_x;
	double ray_dy = - ray->sou_y + ray->rec_y;

	double length = sqrt (ray_dx * ray_dx + ray_dy * ray_dy);
	
	long nreal = long(length / dx * 2 + 1);
/*	
	long ncx_start = get_cell_number(ray->sou_x, ray->sou_y);
	long ncx_end = get_cell_number(ray->rec_x, ray->rec_y);
	
	long ncy_start = get_cell_number(ray->sou_y, ray->sou_y);
	long ncy_end = get_cell_number(ray->rec_y, ray->rec_y);*/

	double ddx = ray_dx / nreal;
	double ddy = ray_dy / nreal;
	
	for (i = 0; i < nreal; i++)
	{
		double cx, cy, x0, x1, y0, y1;
		long ncell, m, n;
		long cells[9];
		cx = ray->sou_x + ddx * i;
		cy = ray->sou_y + ddy * i;
		
		//ncell = get_cell_number(cx, cy);
		ncell = 0;
		double _x = cx - start_x;
		double _y = cy - start_y;
		long ncx = long (_x / dx);
		long ncy = long (_y / dy);

		if ((_x < 0)||(_y < 0))	ncell = -1;
		else
		{
			if ((ncx >= nx) ||(ncy >= ny)) ncell = -1;

		}
		if (ncell == 0) ncell = ncx + nx * ncy;

		if ((ncell >= 0))
		{
			cells[0] = ncell - 1 - nx;
			cells[1] = ncell + 0 - nx;
			cells[2] = ncell + 1 - nx;

			cells[3] = ncell - 1;
			cells[4] = ncell + 0;
			cells[5] = ncell + 1;

			cells[6] = ncell - 1 + nx;
			cells[7] = ncell + 0 + nx;
			cells[8] = ncell + 1 + nx;
			long j;
			for (j = 0; j < 9; j ++)
			{
				ncell = -1;
				if ((cells[j] >=0) && (cells[j] < ray->ncells)) ncell = cells[j];
				if (ncell>= 0) if (ray->l[ncell] < 0)
				{
					m = long(fmod(ncell, nx));
					n = long(ncell / nx);
					x0 = start_x + m * dx;
					x1 = x0 + dx;
					y0 = start_y + n * dy;
					y1 = y0 + dy;

					ray->l[ncell]=distance_in_cell(x0,y0,x1,y1,ray->sou_x, ray->sou_y, ray->rec_x, ray->rec_y);
					if (ray->l[ncell] > 0) 
					{
						ray->L += ray->l[ncell];
						if (mode)
						{
							ray->t[ncell] = ray->l[ncell] / vel->d[ncell];
						}
						else
						{
							ray->t[ncell] = ray->l[ncell] * vel->d[ncell];
						};
						ray->T += ray->t[ncell];
						if (!this->is_milk[ncell]) 
						{
							live_cell[ncell] ++;
							ray->live = true;
						}
						
					}
				}
			};
		};
	};
	if (fabs(ray->L - length) > dx/5)
	{
		CF_Notify("Warning! Low precision!");
		
	}
	return true;
}

void CTomo::direct_problem()
{
	
	CF_Notify("Direct Problem Sloution - START");
	if (is_milk == NULL) this->have_no_milk();
	if (live_beams != NULL) free (live_beams);
	live_beams = (unsigned short *) malloc (this->pck->n * sizeof(short));

	if (live_cell != NULL) free (live_cell);
	live_cell = (unsigned short *) malloc (nx * ny * sizeof(short));
	
	memset(live_beams,0,this->pck->n * sizeof(short));
	memset(live_cell,0,nx * ny * sizeof(short));

	CBeam beam;

	beam.GetMem(nx * ny);
	
	if (main_matrix != NULL) delete main_matrix;

	main_matrix = (CGrid *) new CGrid;
	main_matrix->GetMem(pck->n,nx*ny);
	main_matrix->dx = 1;
	main_matrix->dy = 1;

	long i, j;

	for (i = 0; i < pck->n; i++)
	{
		beam.rec_x = pck->rec_x[i];
		beam.rec_y = pck->rec_y[i];
		beam.sou_x = pck->sou_x[i];
		beam.sou_y = pck->sou_y[i];
		beam_time_bln(&beam);
		if (beam.live) 
		{
			live_beams[i]=1;
			for (j = 0; j < nx * ny; j++) main_matrix->d[i +pck->n*j] = (beam.l[j] > 0 ? float(beam.l[j]) : 0);
		};

		pck->dT[i] = float(beam.T - pck->T[i]);
		//pck->T[i] = beam.T;
		//pck->L[i] = beam.L;
		//pck->A[i] = 1;
	};
	CF_Notify("Direct Problem Solution - FINISH");
	char buf[100];
	sprintf(buf,"Standart deviation: %3.5f", pck->Std());
	CF_Notify(buf);
}

void CTomo::renum()
{
//	CF_Notify("Renumbering cells and beams - START");
	long i;
	long _n = 0;
	for (i = 0; i < pck->n; i++)
	{
		if (live_beams[i] > 0) _n++;
	};

	
	unsigned short * tmp = (unsigned short *)malloc(pck->n * sizeof(short));
	memcpy(tmp, live_beams, pck->n * sizeof(short));

	free(live_beams);
	live_beams = (unsigned short *) malloc (_n*sizeof(short));
	lbn = _n;
	_n = 0;
	for (i = 0; i < pck->n; i++)
	{
		if (tmp[i] > 0) 
		{
			live_beams[_n] = i;
			_n ++;
		};
	};
	
	free(tmp);

	long nn = nx * ny;
	_n = 0;
	for (i = 0; i < nn; i++)
	{
		if (live_cell[i] > 0) _n++;
	};
	tmp = (unsigned short *)malloc(nn * sizeof(short));
	memcpy(tmp, live_cell, nn * sizeof(short));
	lsn = _n;
	_n = 0;
	for (i = 0; i < nn; i++)
	{
		if (tmp[i] > 0)
		{
			live_cell[_n] = i;
			_n++;
		};
	};
	free(tmp);
}


void CTomo::compact_matrix()
{
	CF_Notify("Matrix compacting - START");
	char buf[128];
	sprintf(buf,"Number of equations: %d",lbn);
	CF_Notify(buf);
	sprintf(buf,"Number of cells: %d",lsn);
	CF_Notify(buf);

	if (small_matrix != NULL) delete small_matrix;
	small_matrix = (CGrid *) new CGrid();//(lsn * lbn);
	small_matrix->GetMem(lbn,lsn);
	small_matrix->dx = 1;
	small_matrix->dy = 1;
	for (long i = 0; i < lbn; i++)
		for (long j = 0; j < lsn; j++)
		{
			small_matrix->d[i + j * lbn] = main_matrix->d[live_beams[i] + live_cell[j] * pck->n];
		};

	delete main_matrix;
	main_matrix = NULL;
	CF_Notify("Matrix compacting - END");

}



void CTomo::results()
{
/*
  for i:=0 to lsn.total-1 do begin
    (VD_PElement(_X,i))^:=min (MAX_V_CORRECTION,VD_Element(_X,i));
    vim[lsn.ln[i]]:=vim[lsn.ln[i]]*(1/(1-VD_Element(_X,i)));
  end;
  V_free(_X);
*/	
}

bool CTomo::Main(const char *pick_file, const char *vel_file, const char *milk, const char *res, double max_v_change, double tol, long max_number_of_beams)
{
	CF_Notify("Tomography main engine started");
	this->FreeMem();
	CF_Notify("Loading initial times");
	pck = (CPick *) new CPick();
	if (!pck->ReadFromFile(pick_file)) 
	{
		FreeMem(); 
		CF_Notify("Error loading initial pick file");
		return false;
	};

	CF_Notify("Loading initial velocity model...");
	if (!get_velocity_from_file(vel_file))
	{
		FreeMem(); 
		CF_Notify("Error loading initial velocity file");
		return false;
	};

    if (milk == NULL) {
        this->have_no_milk();
    } else
    {
        CF_Notify("Loading live cells file...");
        if (!get_milk_from_file(milk))
        {
            FreeMem();
            CF_Notify("Error loading live cells file");
            return false;
        };
    }

	this->tolerance = tol;
	this->max_vel_change = max_v_change;
	pck->ReduceNumberOfEntries(max_number_of_beams);

	CF_Notify("Entering direct problem block");
	direct_problem();
	CF_Notify("Leaving direct problem block");

	CF_Notify("Entering matrix compaction block");
	renum();
	CF_Notify("Leaving matrix compaction block");

	compact_matrix();

	CF_Notify("Entering matrix inversion block");
	this->tolerance = tol;
	//invert();
	Invert_LAPACK();
	CF_Notify("Leaving matrix inversion block");

	CF_Notify("Saving results");
	vel->FastWriteDSBB(res);
	CF_Notify("Done.");
	
	CF_Notify("Error estimation...");

	this->StdError();


	this->FreeMem();
	return true;
}

void CTomo::FreeMem()
{
	if (is_milk != NULL) free(is_milk);
	if (vel != NULL) delete (vel);
	if (this->main_matrix != NULL) delete main_matrix;
	if (this->small_matrix != NULL) delete small_matrix;
	if (this->pck != NULL) delete pck;
	if (this->live_beams != NULL) free (live_beams);
	if (this->live_cell != NULL) free (live_cell);
	live_beams = NULL;
	live_cell = NULL;

	is_milk = NULL;
	vel = NULL;
	main_matrix = NULL;
	small_matrix = NULL;
	pck = NULL;
}

double CTomo::StdError()
{
	CF_Notify("Direct Problem Sloution for Error Estimation - START");
	CBeam beam;
	beam.GetMem(nx * ny);

	this->have_no_milk();

	long i, j;
	for (i = 0; i < pck->n; i++)
	{
		beam.rec_x = pck->rec_x[i];
		beam.rec_y = pck->rec_y[i];
		beam.sou_x = pck->sou_x[i];
		beam.sou_y = pck->sou_y[i];
		beam_time_bln(&beam);
		pck->dT[i] = float(beam.T - pck->T[i]);

		//pck->T[i] = beam.L;
		//pck->A[i] = beam.L - pck.L[i];
	};
	CF_Notify("Direct Problem Solution for Error Estimation - FINISH");
	char buf[100];
	double std = pck->Std();

	sprintf(buf,"Standart deviation: %3.5f", std);
	CF_Notify(buf);	
	return std;
}

void CTomo::Invert_LAPACK()
{

//void    dgelsd(int *m,int *n,int *nrhs,double *a,int *lda,double *b,int *ldb,double *s,double *rcond,int *rank,double *work,int *lwork,int *iwork,int *info);	
	int  m = lbn,
		 n = lsn;
	double * A = (double *) malloc (sizeof(double)*m*n);
	double * b = (double *) malloc (sizeof(double)*(m > n ? m : n));
	
	memset (A,0,sizeof(double)*m*n);
	memset (b,0,sizeof(double)*(m > n ? m : n));
	long i,j;

	for (i = 0; i < lbn; i++)
	{
		b[i] = pck->dT[live_beams[i]];
		for (j = 0; j < lsn; j++)
		{
			A[i+m*j] = small_matrix->d[i + lbn * j];
		}
	}
	delete small_matrix;
	small_matrix = NULL;
	
	int lda = m,
		ldb = (m > n ? m : n);

	double rcond = tolerance;
	
	int smlsiz = 25,
		lwork,
		* iwork,
		iw_size,
		rwork;
	double _ = log(double(fmin(m,n)) / (smlsiz + 1))/log(2.0);
	_ = _ + 1;
	int nlvl = int(_);

	if (m >= n) 
	{
		lwork = 12*n + 2*n*smlsiz + 8 * n * nlvl + n + (smlsiz + 1)*(smlsiz + 1);
	}
	else
	{
		lwork = 12*m + 2*m*smlsiz + 8 * m * nlvl + m + (smlsiz + 1)*(smlsiz + 1);
	};
	lwork *= 2;
	
	iw_size = 3 * fmin(m,n)*nlvl + 11*fmin(m,n);
	iw_size *= 2;

	iwork = (int *) malloc (iw_size*sizeof(int));
	//rwork = -1;

	int info = 0;
	int nrhs = 1;
	
	double  * s = (double *) malloc (fmin(m,n)*sizeof(double));
	int rank;
	double * work = (double *) malloc(sizeof(double) * lwork);
	
	CF_Notify("dgelsd - START");
    
    /*lapack_int LAPACKE_dgelsd( int matrix_order, lapack_int m, lapack_int n,
                              lapack_int nrhs, double* a, lapack_int lda,
                              double* b, lapack_int ldb, double* s, double rcond,
                              lapack_int* rank );*/
	
    LAPACKE_dgelsd(LAPACK_COL_MAJOR,m,n,nrhs,A,lda,b,ldb,s,rcond,&rank);//,work,&lwork,iwork,&info);

	CF_Notify("dgelsd - FINISH");

	free(work);
	free(iwork);
	free(A);
	free(s);
	for (i = 0; i < lsn; i++)
	{
		this->vel->d[live_cell[i]] /= (1.0 - (b[i] < max_vel_change ? b[i] : max_vel_change));
	}
	free(b);

}

bool CTomo::Main_direct(const char *pick_file, const char *vel_file, const char *res)
{
	CF_Notify("Tomography main engine started - sound speed mode");
	this->FreeMem();
	CF_Notify("Loading initial times");
	pck = (CPick *) new CPick();
	if (!pck->ReadFromFile(pick_file)) 
	{
		FreeMem(); 
		CF_Notify("Error loading initial pick file");
		return false;
	};

	CF_Notify("Loading initial velocity model...");
	if (!get_velocity_from_file(vel_file))
	{
		FreeMem(); 
		CF_Notify("Error loading initial velocity file");
		return false;
	};
	
	this->have_no_milk();

	CF_Notify("Entering direct problem block");
	direct_problem4direct();
	CF_Notify("Leaving direct problem block");

	CF_Notify("Saving results");
	pck->WriteToFile(res);

	return true;
}

void CTomo::direct_problem4direct()
{
	CF_Notify("Direct Problem Sloution for Direct Problem - START");
	if (is_milk == NULL) this->have_no_milk();
	/*if (live_beams != NULL) free (live_beams);
	live_beams = (unsigned short *) malloc (this->pck->n * sizeof(short));*/

	if (live_cell != NULL) free (live_cell);
	live_cell = (unsigned short *) malloc (nx * ny * sizeof(short));
	memset(live_cell,0,nx * ny * sizeof(short));
	
	//memset(live_beams,0,this->pck->n * sizeof(short));

	CBeam beam;

	beam.GetMem(nx * ny);
	
	/*if (main_matrix != NULL) delete main_matrix;

	main_matrix = (CGrid *) new CGrid;
	main_matrix->GetMem(pck->n,nx*ny);
	main_matrix->dx = 1;
	main_matrix->dy = 1;*/

	long i, j;
	long m = pck->n / 20 + 1;

	char buf[100];

	for (i = 0; i < pck->n; i++)
	{
		beam.rec_x = pck->rec_x[i];
		beam.rec_y = pck->rec_y[i];
		beam.sou_x = pck->sou_x[i];
		beam.sou_y = pck->sou_y[i];
		beam_time_bln(&beam);
		/*if (beam.live) 
		{
			live_beams[i]=1;
			for (j = 0; j < nx * ny; j++) main_matrix->d[i +pck->n*j] = (beam.l[j] > 0 ? float(beam.l[j]) : 0);
		};*/

		if (mode == SSPEED)
		{
			pck->dT[i] = float(beam.T - pck->T[i]);
			pck->T[i] = beam.T;
		}

		if (fabs(pck->L[i] - beam.L) > 0.01) 
		{
			pck->A[i] = 0;
			sprintf(buf,"Ray-tracing error in line no.: %d", i);
			CF_Notify(buf);
		}
		else
		{
			if (mode == SSPEED)
			pck->A[i] = 1;
			else
				pck->A[i] = beam.T;
		}
		

		if (i % m == 0)
		{
			sprintf(buf,"Percent completed: %3.5f", float(i) / pck->n * 100.0);
			CF_Notify(buf);
		};


		//pck->A[i] = 1;
	};
	CF_Notify("Direct Problem Solution  for Direct Problem - FINISH");
}

bool CTomo::Main_direct_Att(const char *pick_file, const char *att_file, const char *res)
{
	CF_Notify("Tomography main engine started - attenuation mode");
	this->FreeMem();
	mode = ATTENUATION;
	CF_Notify("Loading initial times");
	pck = (CPick *) new CPick();
	if (!pck->ReadFromFile(pick_file)) 
	{
		FreeMem(); 
		CF_Notify("Error loading initial pick file");
		return false;
	};

	CF_Notify("Loading initial velocity model...");
	if (!get_velocity_from_file(att_file))
	{
		FreeMem(); 
		CF_Notify("Error loading initial velocity file");
		return false;
	};
	
	this->have_no_milk();

	CF_Notify("Entering direct problem block");
	direct_problem4direct_att();
	CF_Notify("Leaving direct problem block");

	CF_Notify("Saving results");
	pck->WriteToFile(res);

	return true;
}

void CTomo::direct_problem4direct_att()
{
	CF_Notify("Direct Problem Sloution for Direct Problem - START");
	if (is_milk == NULL) this->have_no_milk();
	/*if (live_beams != NULL) free (live_beams);
	live_beams = (unsigned short *) malloc (this->pck->n * sizeof(short));*/

	if (live_cell != NULL) free (live_cell);
	live_cell = (unsigned short *) malloc (nx * ny * sizeof(short));
	memset(live_cell,0,nx * ny * sizeof(short));
	
	//memset(live_beams,0,this->pck->n * sizeof(short));

	CBeam beam;

	beam.GetMem(nx * ny);
	
	/*if (main_matrix != NULL) delete main_matrix;

	main_matrix = (CGrid *) new CGrid;
	main_matrix->GetMem(pck->n,nx*ny);
	main_matrix->dx = 1;
	main_matrix->dy = 1;*/

	long i, j;
	long m = pck->n / 20;
	char buf[100];

	for (i = 0; i < pck->n; i++)
	{
		beam.rec_x = pck->rec_x[i];
		beam.rec_y = pck->rec_y[i];
		beam.sou_x = pck->sou_x[i];
		beam.sou_y = pck->sou_y[i];
		beam_time_bln(&beam);
		/*if (beam.live) 
		{
			live_beams[i]=1;
			for (j = 0; j < nx * ny; j++) main_matrix->d[i +pck->n*j] = (beam.l[j] > 0 ? float(beam.l[j]) : 0);
		};*/

		pck->dT[i] = float(beam.T - pck->T[i]);
		//pck->T[i] = beam.T;
		if (fabs(pck->L[i] - beam.L) > 0.01) 
		{
			pck->A[i] = 0;
			sprintf(buf,"Ray-tracing error in line no.: %d", i);
			CF_Notify(buf);
		}
		else
			pck->A[i] = beam.T;
		

		if (i % m == 0)
		{
			sprintf(buf,"Percent completed: %3.5f", float(i) / pck->n * 100.0);
			CF_Notify(buf);
		};


		//pck->A[i] = 1;
	};
	CF_Notify("Direct Problem Solution  for Direct Problem - FINISH");
}


