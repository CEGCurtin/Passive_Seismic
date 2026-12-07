function [nx,ny,dx,dy,min_x,min_y,min_z,max_z,data]=grd_read(fi_name)

f=fopen(fi_name,'rb');
s=char(rot90(fread(f,4,'uchar')));

%disp(s);
if s=='DSBB'
   % disp('Binary grid file');
   nx=fread(f,1,'uint16');
   ny=fread(f,1,'uint16');
   min_x=fread(f,1,'float64');
   max_x=fread(f,1,'float64');
   dx=(max_x-min_x)/(nx);
   min_y=fread(f,1,'float64');
   max_y=fread(f,1,'float64');
   dy=(max_y-min_y)/(ny);
   min_z=fread(f,1,'float64');
   max_z=fread(f,1,'float64');
     data=fread(f,[nx,ny],'float32');
   %for j=1:(ny)
   %   for i=1:(nx)
   %      data(i,j)=fread(f,1,'float32');
   %   end;
   %end;
elseif s=='DSAA'
   disp('ASCII grid file');
   fclose(f); f=fopen(fi_name,'rt'); fgets(f);
   nx=fscanf(f,'%d',1);
   ny=fscanf(f,'%d',1);
   min_x=fscanf(f,'%f',1);
   max_x=fscanf(f,'%f',1);
   dx=(max_x-min_x)/(nx);
   min_y=fscanf(f,'%f',1);
   max_y=fscanf(f,'%f',1);
   dy=(max_y-min_y)/(ny);
   min_z=fscanf(f,'%f',1);
   max_z=fscanf(f,'%f',1);
   %for j=1:(ny)
   %   for i=1:(nx)
   %      data(i,j)=fscanf(f,'%f',1);
   %   end;
   %end;
     data=fscanf(f,'%f',[nx,ny]);
else
   disp('ERROR - Not a grid file');
end;
fclose (f);

