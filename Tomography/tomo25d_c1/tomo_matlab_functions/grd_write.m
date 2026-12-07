function res=grd_write(nx,ny,dx,dy,min_x,min_y,min_z,max_z,data,fi_name);
TYPE=[68 83 66 66];
f=fopen(fi_name,'wb');
fwrite(f,TYPE,'uchar');
fwrite(f,nx,'uint16'); fwrite(f,ny,'uint16');
fwrite(f,min_x,'float64'); fwrite(f,min_x+(nx-1)*dx,'float64');
fwrite(f,min_y,'float64'); fwrite(f,min_y+(ny-1)*dy,'float64');
fwrite(f,min_z,'float64'); fwrite(f,max_z,'float64');
%for j=1:ny
%      for i=1:nx
%         fwrite(f,data(i,j),'float32');
%      end;
%   end;
fwrite(f,data,'float32');

fclose (f);
