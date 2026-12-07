#define USE_LOG_FILES
#include <stdio.h>
#include <time.h>
#include <string.h>
#include "c_func.h"
#include <math.h>
void CF_Print_Time_From_Start(char *buf);
void CF_Print_Current_Time(char *buf);

#ifndef USE_LOG_FILES

void CF_Notify(const char * str)
{
	char buf0[20], buf1[20], buf[512];
	CF_Print_Time_From_Start(buf1);
	CF_Print_Current_Time(buf0);
	sprintf(buf,"%s%s %s\n",buf0,buf1,str);
	printf("%s",buf);
}

#else

void CF_Notify(const char * str)
{
	char buf0[20], buf1[20], buf[512];
	CF_Print_Time_From_Start(buf1);
	CF_Print_Current_Time(buf0);
	sprintf(buf,"%s%s %s\n",buf0,buf1,str);
	FILE * f;
	f = fopen("log.txt","at");
	fprintf(f,"%s",buf);
	fclose(f);
	printf("%s",buf);
};

#endif

long int Starting_Time = -1;

void CF_Reset_Timer()
{
	time(&Starting_Time);
};

void CF_Print_Current_Time(char *buf)
{
	long c_time = time(NULL);
	struct tm *newtime;
    newtime = localtime( &c_time ); /* Convert to local time. */

	/*ctime = long (fmod(ctime,86400));
	short hour = short(ctime / 3600);
	short minute = short(fmod (ctime,3600) / 60);
	short sec = short (fmod(ctime,60));*/
//	sprintf(buf,"%s",asctime(newtime));
	sprintf(buf,"%2d:%2d:%2d|",newtime->tm_hour,newtime->tm_min,newtime->tm_sec);
//	delete newtime;
};

void CF_Print_Time_From_Start(char *buf)
{
	if (Starting_Time < 0) CF_Reset_Timer();
	sprintf(buf,"%6d|",time(NULL) - Starting_Time);
};