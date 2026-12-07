%=========================================================================
% Writes SEGY file
%
% v.0.1, 17/02/2015, R. Pevzner, Curtin University
%
%
%=========================================================================

function [res] = fWriteSEGY_ext_date(fname,D,dt,ffid,chan,offset,...
    s_line, sou_sloc, sou_x,sou_y,sou_elev,...
    r_line,rec_sloc,rec_x,rec_y,rec_elev,depth,...
    gps_time,rec_h2od,sou_h2od,...
    year,day,hour,minute,sec)


res = 0;

lat_scal = -100;
vert_scal = -10;

f = fopen(fname,'wb');
fwrite(f,zeros(80,40,'int8'),'int8');

SEGY_BFHeader = fMakeSEGYEmptyBinaryFileHeader();
SEGY_THeader = fMakeSEGYEmptyTraceHeader();
BFH = SEGY_BFHeader;
TH = SEGY_THeader;

np = size(D,1);
dt = dt*1000;
ntrc = size(D,2);

BFH.ntrc = ntrc;
BFH.samrt = dt; % 1ms
BFH.snum = np; %smaples
switch class(D)
    case 'int16'
        BFH.sfor = 3;
    otherwise
        D = single(D);
        BFH.sfor = 1;
end


TH.trc_type = int16(1);
TH.numsmp = uint16(np);
TH.dt = int16(dt);

%write binary FH
BFH_names = fieldnames(BFH);
for n = 1:length(BFH_names)
    ccl = class(SEGY_BFHeader.(char(BFH_names(n))));
    %cle = length(SEGY_BFHeader.(char(BFH_names(n))));
    fwrite(f,BFH.(char(BFH_names(n))),ccl);
    %disp(ccl);
end

TH_names = fieldnames(TH);
TH.gps_time = gps_time(1);      %   New
% TH.gps_time = gps_time(n);    %   Old - out of range if nTraces < length(BFH_names)
TH_c = zeros(1,240,'uint8');

TH.coord_scalar = int16(lat_scal);
TH.elevdepth_scalar = int16(vert_scal);


nTHs = length(TH_names);
TH_offs = zeros(1,nTHs);
TH_bites = zeros(1,nTHs);

TH_off_s = fMakeSEGYEmptyTraceHeader;
TH_bites_s = fMakeSEGYEmptyTraceHeader;

co = 1;
for k = 1:nTHs
    ccla = class(SEGY_THeader.(char(TH_names(k))));
    TH_offs(k) = co;
    clen = length(SEGY_THeader.(char(TH_names(k))));
    switch ccla
        case 'int8'
            co = co + 1*clen;
            TH_bites(k) = 1*clen;
        case 'int16'
            co = co + 2*clen;
            TH_bites(k) = 2*clen; 
        case 'int32'
            co = co + 4*clen;
            TH_bites(k) = 4*clen;
        case 'single'
            co = co + 4*clen;
            TH_bites(k) = 4*clen;
        case 'double'
            co = co + 8*clen;
            TH_bites(k) = 8*clen;
    end
    TH_c(TH_offs(k):(TH_offs(k)+TH_bites(k)-1)) = typecast(TH.(char(TH_names(k))),'uint8');   
    
    TH_off_s.(char(TH_names(k))) = TH_offs(k);
    TH_bites_s.(char(TH_names(k))) = TH_bites(k);
    
end


    
for n = 1:ntrc
    %update trace header fields here
    %TH.ffid = int32(ffid(n));
    TH_c(TH_off_s.ffid:(TH_off_s.ffid+TH_bites_s.ffid-1)) = typecast(int32(ffid(n)),'uint8');
    %TH.chan = int32(chan(n));
    TH_c(TH_off_s.chan:(TH_off_s.chan+TH_bites_s.chan-1)) = typecast(int32(chan(n)),'uint8');
    %     TH.s_line = int16(s_line(n));
    TH_c(TH_off_s.s_line:(TH_off_s.s_line+TH_bites_s.s_line-1)) = typecast(int16(s_line(n)),'uint8');
    %     TH.sou_sloc = int32(sou_sloc(n));
    TH_c(TH_off_s.sou_sloc:(TH_off_s.sou_sloc+TH_bites_s.sou_sloc-1)) = typecast(int32(sou_sloc(n)),'uint8');
    %     TH.sou_x = int32(sou_x(n) * abs(lat_scal));
    %     TH.sou_y = int32(sou_y(n) * abs(lat_scal));
    TH_c(TH_off_s.sou_x:(TH_off_s.sou_x+TH_bites_s.sou_x-1)) = typecast(int32(sou_x(n) * abs(lat_scal)),'uint8');
    TH_c(TH_off_s.sou_y:(TH_off_s.sou_y+TH_bites_s.sou_y-1)) = typecast(int32(sou_y(n) * abs(lat_scal)),'uint8');  
    %     TH.sou_elev = int32(sou_elev(n) * abs(vert_scal));
    TH_c(TH_off_s.sou_elev:(TH_off_s.sou_elev+TH_bites_s.sou_elev-1)) = typecast(int32(sou_elev(n) * abs(vert_scal)),'uint8');  
    
    
    %     TH.r_line = int16(r_line(n));
    TH_c(TH_off_s.r_line:(TH_off_s.r_line+TH_bites_s.r_line-1)) = typecast(int16(r_line(n)),'uint8');
    %     TH.rec_sloc = int32(rec_sloc(n));
    TH_c(TH_off_s.rec_sloc:(TH_off_s.rec_sloc+TH_bites_s.rec_sloc-1)) = typecast(int32(rec_sloc(n)),'uint8');
    
    %     TH.rec_x = int32(rec_x(n) * abs(lat_scal));
    %     TH.rec_y = int32(rec_y(n) * abs(lat_scal));
    TH_c(TH_off_s.rec_x:(TH_off_s.rec_x+TH_bites_s.rec_x-1)) = typecast(int32(rec_x(n) * abs(lat_scal)),'uint8');
    TH_c(TH_off_s.rec_y:(TH_off_s.rec_y+TH_bites_s.rec_y-1)) = typecast(int32(rec_y(n) * abs(lat_scal)),'uint8');  

    %     TH.offset = int32(offset(n));% * abs(lat_scal));

    TH_c(TH_off_s.offset:(TH_off_s.offset+TH_bites_s.offset-1)) = typecast(int32(offset(n)),'uint8');  

    %     TH.rec_elev = int32(rec_elev(n) * abs(vert_scal));
    TH_c(TH_off_s.rec_elev:(TH_off_s.rec_elev+TH_bites_s.rec_elev-1)) = typecast(int32(rec_elev(n) * abs(vert_scal)),'uint8');  

    %     TH.depth = int32(depth(n) * abs(vert_scal));
    TH_c(TH_off_s.depth:(TH_off_s.depth+TH_bites_s.depth-1)) = typecast(int32(depth(n) * abs(vert_scal)),'uint8');  
    
    TH_c(TH_off_s.rec_h2od:(TH_off_s.rec_h2od+TH_bites_s.rec_h2od-1)) = typecast(int32(rec_h2od(n) * abs(vert_scal)),'uint8');  
    TH_c(TH_off_s.sou_h2od:(TH_off_s.sou_h2od+TH_bites_s.sou_h2od-1)) = typecast(int32(sou_h2od(n) * abs(vert_scal)),'uint8');  

    %
    %
    %
    
    TH_c(TH_off_s.year:(TH_off_s.year+TH_bites_s.year-1)) = typecast(int16(year(n)),'uint8');
    TH_c(TH_off_s.day:(TH_off_s.day+TH_bites_s.day-1)) = typecast(int16(day(n)),'uint8');
    TH_c(TH_off_s.hour:(TH_off_s.hour+TH_bites_s.hour-1)) = typecast(int16(hour(n)),'uint8');
    TH_c(TH_off_s.minute:(TH_off_s.minute+TH_bites_s.minute-1)) = typecast(int16(minute(n)),'uint8');
    TH_c(TH_off_s.sec:(TH_off_s.sec+TH_bites_s.sec-1)) = typecast(int16(sec(n)),'uint8');
%     for k = 1:nTHs
%         %ccl = class(SEGY_THeader.(char(TH_names(k))));
%         %cle = length(SEGY_THeader.(char(TH_names(n))));
%         %fwrite(f,TH.(char(TH_names(k))),ccl);
%         %disp(ccl);
%     %    TH_c(TH_offs(k):(TH_offs(k)+TH_bites(k)-1)) = typecast(TH.(char(TH_names(k))),'uint8');
%         %fwrite(f,TH.(char(TH_names(k))),char(ccla(k)));
% 
%     end;
    fwrite(f,TH_c,'uint8');
    fwrite(f,D(:,n),class(D));
end
fclose(f);

end

