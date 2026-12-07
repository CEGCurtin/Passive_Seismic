
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
%   STEP 03: DELIVERY SCRIPT (2.5Dc)                                      %
%   - Operates purely on the .grd azimuth-slice outputs, independent of   %
%     how they were produced.                                             %
%   - All paths are local to 2.5Dc.                                       %
%                                                                         %
%                                                                         %
%                                                                         %
%                                                                         %
%                                                                         %
%                                                                         %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc;
clear;
tstart = tic();

%% CHOOSE TOMOGRAPHY ENGINE

tomoEngine = "straight";   % "straight" | "curved" | "multiscale"
                              % NOTE: must match whatever S01/S02 were run with,
                              % since it selects which job folder to read from.
switch tomoEngine
    case "straight";   engineTag = "_straight";
    case "curved";     engineTag = "_curved";
    case "multiscale"; engineTag = "_multiscale";
end

%% DEFINE AND ADD PATHS

dsHome        = pwd;
jobDirBase    = "tomo_TTfull_monitor_";

% log_tomo.txt lives alongside this engine's job output (jobs\tomo_TTfull
% <engineTag>\).
jobHomeAbs = fullfile(dsHome, "jobs", "tomo_TTfull" + engineTag);
if ~exist(jobHomeAbs, 'dir')
    mkdir(jobHomeAbs)
end

diary(fullfile(jobHomeAbs, "log_matlab.txt"));
start_time = datetime("now");
fprintf ('<strong>Delivery script started on: </strong> %s\n', start_time);
fprintf ('---------------------------------------------------------------------------\n');

% v_init_fname is resolved (as an absolute path) BEFORE the cd's below, so it
% stays correct regardless of how deep tomoOutPath is nested. It's 2.5Dc's
% own local copy (regenerated per-run by tomoSliceRun/tomoSliceRunPyGIMLi).
v_init_fname     = fullfile(dsHome, "grids", "velInit1d_2x2.grd");
jobNameBase      = "tomo2D_az";

% grd_read.m lives in tomo_matlab_functions\ -- add it to the path (before
% the cd's below, using an absolute path) so it stays reachable afterward.
addpath(fullfile(dsHome, "tomo_matlab_functions"));

%% DEFINE SURVEY PARAMETERS

Monitors_List = ["6" "9" "14"];

%% DELIVER SGY FOR EACH MONITOR

grnx=100;
grdx=2;
grminx=-80;

g2dx=grminx:grdx:(grminx+grdx*(grnx-1));

wbr3_x=657793.44;
wbr3_y=5733897.82;

for monitor = Monitors_List
    tomoOutPath      = ".\jobs\tomo_TTfull" + engineTag + "\" + jobDirBase + monitor;
    tomoDeliveryPath = "..\..\..\delivery\tomo_TTfull" + engineTag + "\" + jobDirBase + monitor + "\sgy";

    cd (tomoOutPath);

    % create delivery directory (mirrors S04's pics\ directory handling)
    if ~exist(tomoDeliveryPath, 'dir')
        mkdir(tomoDeliveryPath)
    end

    flist_bl = dir(jobNameBase + "*BL.grd");
    flist_mt = dir(jobNameBase + "*MT.grd");

    nfiles = length(flist_bl);

    ifname = flist_bl(1).folder + "\" + flist_bl(1).name;
    [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vtomo]=grd_read(ifname);
    [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vtomo]=grd_read(v_init_fname);

    cdpx=[];
    cdpy=[];
    zz = zeros(1,nx)';
    for az = 0:2:178
        azr = pi*az/180.0;
        ex=cos(pi/2 - azr);
        ey=sin(pi/2 - azr);
        cdpx = wbr3_x + ex.*g2dx;
        cdpy = wbr3_y + ey.*g2dx;

        fbl = dir (jobNameBase + az + "*BL.grd");
        ifname = fbl(1).folder + "\" + fbl(1).name;
        ofname = jobNameBase + az +"_BL";

        [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vtomo]=grd_read(ifname);

        fWriteSEGY_ext_date(sprintf('%s/%s%s.sgy',tomoDeliveryPath,ofname,''),vtomo',dy,zz,1:nx,zz,...
                zz, 1:nx, cdpx, cdpy,zz,...
                zz,zz,zz,zz,zz,zz,...
                zz+double(min_y),zz,zz,...
                zz,zz,zz,zz,zz);

        fmt = dir (jobNameBase + az + "*MT.grd");
        ifname = fmt(1).folder + "\" + fmt(1).name;
        ofname = jobNameBase + az +"_MT";

        [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vtomo]=grd_read(ifname);

        fWriteSEGY_ext_date(sprintf('%s/%s%s.sgy',tomoDeliveryPath,ofname,''),vtomo',dy,zz,1:nx,zz,...
                zz, 1:nx, cdpx, cdpy,zz,...
                zz,zz,zz,zz,zz,zz,...
                zz+double(min_y),zz,zz,...
                zz,zz,zz,zz,zz);
    end

    fprintf ("Monitor " + monitor + " delivery completed.\n");
    cd("..\..\..\")
end

tend = toc();
end_time = datetime("now");
fprintf ("Delivery for all monitor surveys completed.\n")
fprintf ('<strong>Delivery script ended on: </strong> %s\n', end_time);
fprintf ('<strong>Elapsed time: </strong> %s\n', end_time-start_time);
fprintf ('---------------------------------------------------------------------------\n');
diary off;
