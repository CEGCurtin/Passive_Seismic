
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
%   STEP 02: INTERPOLATE RESULTS SCRIPT (2.5Dc)                           %
%   - Operates purely on the .grd azimuth-slice outputs, independent of   %
%     how they were produced (straight-ray Tomography.exe vs              %
%     curved-ray pyGIMLi).                                                %
%   - Survey data (picks/, misc/) are local copies                        %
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
                              % NOTE: must match whatever S01 was run with,
                              % since it selects which job folder to read from.
switch tomoEngine
    case "straight";   engineTag = "_straight";
    case "curved";     engineTag = "_curved";
    case "multiscale"; engineTag = "_multiscale";
end

%% DEFINE AND ADD PATHS

dsHome      = pwd;
jobNameBase  = "tomo2D_az";

% grd_read.m lives in tomo_matlab_functions\ -- add it to the path so it's
% callable from here (and stays reachable after the 'cd's below).
addpath(fullfile(dsHome, "tomo_matlab_functions"));

%% DEFINE SURVEY PARAMETERS

% Baselines: 1 - incomplete, 2 - used here, 3, 4
Baseline = ["2"];

% list of monitors to run:
% monitors 11 & 12 had acquisition issues
% monitors 6-9 had cables only, others also had unite nodes
Monitors_List = ["5" "6" "7" "8" "9" "10" "13" "14"];   % complete list
Cables_Only   = [ 0   1   1   1   1    0    0    0 ];   % 1=cables only

Monitors_List = [ "6" "9" "14"];                        % subset
Cables_Only   = [  1   1    0 ];

fprintf ('Baseline: %s, \n', Baseline);
fprintf ('Monitor(s): ');
fprintf ('%d, ', int64(str2double(Monitors_List)));
fprintf ('\n---------------------------------------------------------------------------\n');

%% LOAD FIRST-BREAK PICKS

% choose first break picks (full/raw or smoothed)
pathPreset = 0; % 0- raw picks, 1- smoothed picks

% raw first break picks (local copy, migrated from 2.5Ds)
pickName_bl  = fullfile(dsHome, "picks", "full", "s_line" + Baseline + "_full_FBPICK.txt"); % baseline M2 picks
pickName_mt1 = fullfile(dsHome, "picks", "full", "s_line");                                 % monitor picks
pickName_mt3 = "_full_FBPICK.txt";                                                          %

env.TomoHome = fullfile(".");
env.JobHome  = env.TomoHome + "\jobs\tomo_TTfull" + engineTag;
jobDirBase  = "tomo_TTfull_monitor_";

% smoothed & QCed first break picks
if (pathPreset == 1)
    pickName_bl  = fullfile(dsHome, "picks", "sm5x5x5", "s_line2_sm5.txt"); % baseline picks
    pickName_mt1 = fullfile(dsHome, "picks", "sm5x5x5", "s_line");          % monitor picks
    pickName_mt3 = "_sm5.txt";                                              %

    env.TomoHome = ".";
    env.JobHome  = env.TomoHome + "\jobs\tomo_TTsm5"  + engineTag;
    jobDirBase  = "tomo_TTsm5_monitor_";
end

% create job directory
if ~exist(env.JobHome, 'dir')
    mkdir(env.JobHome)
end

% log_tomo.txt lives alongside this engine's job output (jobs\tomo_TTfull
% <engineTag>\).
diary(fullfile(dsHome, env.JobHome, "log_matlab.txt"));
start_time = datetime("now");
fprintf ('<strong>Interpolation script started on: </strong> %s\n', start_time);
fprintf ('---------------------------------------------------------------------------\n');

%% DEFINE TOMOGRAPHY AND GEOMETRY PARAMETERS

geom.grid2d.nx=100;
geom.grid2d.ny=60;
geom.grid2d.dx=2;
geom.grid2d.dz=2;
geom.grid2d.min_x=-80;  % X
geom.grid2d.min_z=0;

geom.grid2d.min_v=1.8;
geom.grid2d.max_v=3.0;

geom.x0=657674;
geom.y0=5733833;
geom.elev_zero=-46;

geom.xw0 = 119.2;
geom.yw0 = 64.3;
geom.zw0 = 4.7;

xwE=657782 - geom.x0;
ywE=5733876 - geom.y0;
zwE=124;

% Azimuths
az_step = 2; azmax = 180;   % degrees

%% RUN INTERPOLATION

for monitor = Monitors_List

    jobHome = env.JobHome + "\" + jobDirBase + monitor;
    
    % create job directory
    if ~exist(jobHome, 'dir')
        mkdir(jobHome)
    end
    
    cd (jobHome);
    foutn   = ".\cube_" + jobDirBase + monitor;

    flist_bl = dir(jobNameBase+"*_BL.grd");
    flist_mt = dir(jobNameBase+"*_MT.grd");

    fff=flist_bl;
    flist_bl=[];
    flist_mt=[];

    for i=1:length(fff)
        flist_bl = [flist_bl; dir(jobNameBase+i*2+"_BL.grd")];
        flist_mt = [flist_mt; dir(jobNameBase+i*2+"_MT.grd")];
    end

    xv=[];yv=[];zv=[];vels_bl=[];vels_mt=[];

    szz=2; szx=3;
    vl=[1.5 3.0];


    fprintf ("Reading binary grid files:\n");
    for az_deg = 0:az_step:azmax-az_step
        az = pi*az_deg/180.0;
        esou = [xwE ywE zwE] - [geom.xw0 geom.yw0 geom.zw0]; esou = esou./vecnorm(esou);
        e2dx = [cos(pi/2 - az) sin(pi/2 - az) 0];

        if_bl = dir(jobNameBase + az_deg + "_BL.grd");
        if_mt = dir(jobNameBase + az_deg + "_MT.grd");

        fprintf ('Azimuth: %d \n', az_deg);

        [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vbl]=grd_read(if_bl.name);
        [nx,ny,dx,dy,min_x,min_y,min_z,max_z,vmt]=grd_read(if_mt.name);

        for ix = 1:nx
            for iz = 1:ny
                x = geom.xw0 + e2dx(1).*(min_x + ix*dx) + esou(1)*(min_y + iz*dy);
                y = geom.yw0 + e2dx(2).*(min_x + ix*dx) + esou(2)*(min_y + iz*dy);
                z = geom.zw0 + e2dx(3).*(min_x + ix*dx) + esou(3)*(min_y + iz*dy);
                xv = [xv; x];
                yv = [yv; y];
                zv = [zv; z];

            end
        end
        vbl=vbl'; vmt=vmt';
        vels_bl = [vels_bl; vbl(:)];
        vels_mt = [vels_mt; vmt(:)];

    end

    fprintf ('---------------------------------------------------------------------------\n');
    fprintf ("Starting 3D interpolation:\n");
    SI_bl = scatteredInterpolant(xv, yv, zv, vels_bl);
    SI_mt = scatteredInterpolant(xv, yv, zv, vels_mt);

    x=50:200;
    y=0:150;
    z=0:100;
    [X, Y, Z] = meshgrid(x, y, z);

    Vg_bl = SI_bl (X, Y, Z);
    Vg_mt = SI_mt (X, Y, Z);
    vd = Vg_mt - Vg_bl;

    x0=geom.x0;
    y0=geom.y0;
    save (foutn,"geom","x0", "y0", "x", "y","z","X","Y","Z","Vg_mt","Vg_bl","vd");

    fprintf ("Monitor " + monitor + " interpolated cube completed.\n");
    cd("..\..\..")
    
end

tend = toc();
end_time = datetime("now");
fprintf ("Interpolation for all monitor surveys completed.\n")
fprintf ('<strong>Elapsed time: </strong> %s\n', end_time-start_time);
fprintf ('---------------------------------------------------------------------------\n');
diary off;

%% QC PLOT

% figure; imagesc(squeeze(vd(119,:,:)), [-0.05 0.05])
% figure; imagesc(vd(:,:,30), [-0.1 0.1])

i1 =((vd>-0.12) == (vd < -0.05)) & Z>5;
f=figure; scatter3(X(i1), Y(i1), Z(i1), 64, -vd(i1), 'filled'); set(gca, 'Zdir', 'normal'); colorbar
    f.CurrentAxes.ZDir = 'Reverse';
    axis equal;
    hold on
    plot3 ([geom.xw0 xwE], [geom.yw0 ywE], [geom.zw0 zwE], 'Color', 'black');
    plot3 (xwE, ywE, zwE, '*r');
    campos = [-876.5993 -305.3282 -109.4672];
    f.CurrentAxes.CameraPosition = campos;
    set(groot,'defaultAxesFontSize',14)
    caxis([1.2 2.5]);
    ylabel('Y (m)', 'FontSize', 24);
    xlabel('X (m)', 'FontSize', 24);
    zlabel('Z (m)', 'FontSize', 24);
    title('P wave velocity (km/s)', 'FontSize', 32);
    ax=gca;
    ax.FontSize = 20;

%load fault (local copy migrated from 2.5Ds; resolved before any 'cd' above so it is cwd-independent)
fault = readtable(fullfile(dsHome, "misc", "Brumbys_Fault.xlsx"));
fault.X = fault.X - x0;
fault.Y = fault.Y - y0;
fault.Z = 43-fault.Z ;

%% FUNCTIONS

function mplot (a)
    g = a.g;
    s=a.s;
    r=a.r;
    d=a.d;
    dlims=a.dlims;
    tit=a.t;

    xx=g.xlims(1):g.dx:g.xlims(2);
    zz=g.zlims(1):g.dz:g.zlims(2);

    set(gca,'XLim',[g.xlims(1)-1 g.xlims(2)+1]);
    set(gca,'YLim',[g.zlims(1)-3 g.zlims(2)+3]);

    imagesc(xx, zz, d, dlims); colorbar; colormap (getCustomColormap("cturbo"));
    hold on; plot (s(:,1), s(:,2), '*', 'Color', 'red'); plot (r(:,1), r(:,2), '^', 'Color', 'yellow');
    ylabel('Z (m)', 'FontSize', 24);
    xlabel('X (m)', 'FontSize', 20);
    title(a.t, 'FontSize', 26);
    ax=gca;
ax.FontSize = 20;
end

function mplotb (x, z, d, ttl)
    pcolor(x, z, d');
    colormap = getCustomColormap("turbo");
    set(gca,"YDir","reverse");
    shading interp
    xlabel('X (m)');
    ylabel('Z (m)');
    caxis([1.4 2.4]);
    h = colorbar;
    title("Azimuth " + ttl);
end
