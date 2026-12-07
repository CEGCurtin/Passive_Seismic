
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
%   STEP 01: LAUNCHER SCRIPT (2.5Dc)                                      %
%   - Same survey/geometry/pick setup as 2.5Ds.                           %
%   - The "run tomography for each azimuth" step can use any of THREE     %
%     engines, selected by the tomoEngine switch below:                   %
%       "straight"   = tomoSliceRun        (Tomography.exe)               %
%       "curved"     = tomoSliceRunPyGIMLi (pyGIMLi FMM, single grid)     %
%       "multiscale" = tomoSliceRunPyGIMLi (pyGIMLi FMM, coarse->fine)    %
%   - Survey data (picks, misc) and both solvers (straight-ray            %
%     Solver_Tomo_RP/Tomography.exe, curved-ray Solver_PyGIMLi) are       %
%     LOCAL copies -- 2.5Dc can run fully standalone.                     %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clc;
clear;
tstart = tic();

%% CHOOSE TOMOGRAPHY ENGINE

tomoEngine = "straight";   % "straight" | "curved" | "multiscale" -- see header comment above
                              % engine tag keeps each engine's outputs from overwriting the others when
                              % the same launcher is re-run with tomoEngine changed
switch tomoEngine
    case "straight";   engineTag = "_straight";
    case "curved";     engineTag = "_curved";
    case "multiscale"; engineTag = "_multiscale";
end

%% DEFINE AND ADD PATHS

% All survey data and both solvers are local to 2.5Dc (migrated from
% 2.5Ds/2D) -- no relative reach-out to sibling folders.
env.DsHome = ".";

% tomo25DSetup.m/tomoSliceRun.m/tomoSliceRunPyGIMLi.m (and grd_read.m/
% grd_write.m) live in tomo_matlab_functions\ -- add it to the path so
% they're callable from here.
addpath(".\tomo_matlab_functions");

% Initial velocity model and grid. v_init_fname is regenerated (written) on
% every run by tomoSliceRun/tomoSliceRunPyGIMLi. velmodfname is the
% read-only 1D source profile it's derived from.
if ~exist(".\grids", 'dir')
    mkdir(".\grids")
end
env.v_init_fname = ".\grids\velInit1d_2x2.grd";
env.velmodfname  = env.DsHome + "\tomo_matlab_functions\vel_model.grd";

% tomoSliceRun.m/tomoSliceRunPyGIMLi.m save a vel1d.mat QC diagnostic to
% .\vel\vel1d each run -- ensure the target directory exists first, 
% since save() won't create it.
if ~exist(".\vel", 'dir')
    mkdir(".\vel")
end

% Straight-ray solver
env.TomoExec = env.DsHome + "\Solver_Tomo_RP\Tomography\unprot\Tomography";

% local venv (pygimli/pandas/matplotlib/scipy only), not a system-global conda en
env.PythonExec  = env.DsHome + "\PythonEnv\Scripts\python.exe";

% Curved-ray (pyGIMLi) solvers -- "curved" (single grid) and "multiscale"
% (coarse->fine, each stage warm-started from the previous) are separate
% scripts.
switch tomoEngine
    case "curved"
        env.PyTomoScript = ".\Solver_PyGIMLi\run_tomography_curved_grd.py";
    case "multiscale"
        env.PyTomoScript = ".\Solver_PyGIMLi\run_tomography_multiscale_grd.py";
end

%% DEFINE SURVEY PARAMETERS

% Baselines: 1 - incomplete, 2 - used here, 3, 4
Baseline = ["2"];

% list of monitors to run:
% monitors 11 & 12 had acquisition issues
% monitors 6-9 had cables only, others also had unite nodes

% Monitors_List = ["5" "6" "7" "8" "9" "10" "13" "14"];   % complete list
% Cables_Only   = [ 0   1   1   1   1    0    0    0 ];   % 1=cables only

Monitors_List = [ "6" "9" "14"];                                  % subset
Cables_Only   = [  1   1    0 ];

fprintf ('Baseline: %s, \n', Baseline);
fprintf ('Monitor(s): ');
fprintf ('%d, ', int64(str2double(Monitors_List)));

%% LOAD FIRST-BREAK PICKS

% choose first break picks (full/raw or smoothed)
pathPreset = 0;

% raw first break picks (local copy, migrated from 2.5Ds)
pickName_bl  = env.DsHome + "\picks\full\s_line" + Baseline + "_full_FBPICK.txt"; % baseline M2 picks
pickName_mt1 = env.DsHome + "\picks\full\s_line";                                 % monitor picks
pickName_mt3 = "_full_FBPICK.txt";                                                %

env.TomoHome = ".";
env.JobHome  = env.TomoHome + "\jobs\tomo_TTfull" + engineTag;
jobDirBase   = "tomo_TTfull_monitor_";
jobNameBase  = "tomo2D_az";

% smoothed & QCed first break picks
if (pathPreset == 1)
    pickName_bl  = env.DsHome + "\picks\sm5x5x5\s_line" + Baseline + "_sm5.txt"; % baseline picks
    pickName_mt1 = env.DsHome + "\picks\sm5x5x5\s_line";                         % monitor picks
    pickName_mt3 = "_sm5.txt";                                                   %

    env.TomoHome = ".";
    env.JobHome  = env.TomoHome + "\jobs\tomo_TTsm5" + engineTag;
    jobDirBase  = "tomo_TTsm5_monitor_";
end

% create job directory
if ~exist(env.JobHome, 'dir')
    mkdir(env.JobHome)
end

% log_tomo.txt lives alongside this engine's job output (jobs\tomo_TTfull
% <engineTag>\).
diary(env.JobHome + "\log_matlab.txt");
start_time = datetime("now");
fprintf ('<strong>Launcher script started on: </strong> %s\n', start_time);


%% DEFINE TOMOGRAPHY AND GEOMETRY PARAMETERS

% source trigger delay corrections for baseline and monitors
delayBL = 3.1;
delayMT = 0;

% Sources
env.ssidStart       = 15;       % first source in depth
env.ssidEnd         = 110;      % last source in depth

geom.g2d.dx         = 2;        %

geom.grid2d.nx      = 100;      % number of x grid points on the surface
geom.grid2d.ny      = 60;       % number of y grid points in depth
geom.grid2d.dx      = 2;        % x surface grid spacing
geom.grid2d.dz      = 2;        % z depth grid spacing
geom.grid2d.min_x   = -100;     % smallest x in 2D grid
geom.grid2d.min_z   = 0;        % smallest z in 2D grid

geom.grid2d.min_v   = 1.8;      % minimum p-velocity value
geom.grid2d.max_v   = 3.0;      % maximum p-velocity value

geom.x0             = 657674;   % origin x
geom.y0             = 5733833;  % origin y
geom.elev_zero      = -46;      % origin elevation

geom.xw0            = 119.2;
geom.yw0            = 64.3;
geom.zw0            = 4.7;

% Azimuths
% az_step = 90; azmax = 270;  % degree
az_step = 2; azmax = 180;   % degree
azims = 0:az_step:azmax; % set of azimuths
% azims = 78;

% Inversion (pyGIMLi) parameters
env.pg.secnodes  = 2;
env.pg.lam       = 3000;
env.pg.zweight   = 1.5;

% Multiscale cell size, coarsest-first stage cell sizes (m); last must equal geom.grid2d.dx.
% Leave empty ([]) to let run_tomography_multiscale_grd.py auto-build a chain.
% NOTE: env.pg.cellSizes is intentionally left unset (no field) for "curved" --
% run_tomography_curved_grd.py doesn't accept --cell-sizes, and
% tomoSliceRunPyGIMLi.m only appends the flag when the field is present.
if tomoEngine == "multiscale"
    env.pg.cellSizes = [8 4 2];                        
end

env.pgVerboseLog = false;   % echo the python solver's stdout/stderr to the console

%% SETUP AND RUN TOMOGRAPHY SLICES

slid=1;
for monitor = Monitors_List
    fbp_fname_BL = pickName_bl;
    fprintf ('\nBaseline first-break picks file: %s\n',fbp_fname_BL);
    fbp_fname_MT = pickName_mt1 + monitor + pickName_mt3;
    fprintf ('Monitor(s) first-break picks file: %s\n',fbp_fname_MT);
    fprintf ('---------------------------------------------------------------------------\n');
    fprintf ("<strong>Tomography for monitor</strong> " + monitor + "<strong> started.</strong> \n");
    fprintf ('Azimuth(s): ');
    fprintf ("%d, ",azims);
    fprintf ('\n---------------------------------------------------------------------------\n');

    env.JobName  = jobDirBase + monitor;
    env.DataHome = env.JobHome + "\" + env.JobName;
    env.cablesOnly = Cables_Only(slid);

    if ~exist(env.DataHome, 'dir')
        mkdir(env.DataHome)
    end

    cleanupDataHome(env.DataHome);

    % setup 2D tomography for each Azimuth (method-independent)
    fprintf ("<strong>Tomography setup</strong>\n");
    for az = azims
        fprintf ("Tomo setup for: az = " + az + "\n");

        env.fgname = env.DataHome + "\" + jobNameBase + az + "_BL.txt";
        env.pickConstDelay = delayBL;
        tomo25DSetup (fbp_fname_BL, az, geom, env);

        env.fgname = env.DataHome + "\" + jobNameBase + az + "_MT.txt";
        env.pickConstDelay = delayMT;
        tomo25DSetup (fbp_fname_MT, az, geom, env);
    end

    % run each 2D tomography for each Azimuth - engine chosen by tomoEngine
    fprintf ('---------------------------------------------------------------------------\n');
    fprintf ("<strong>Tomography runs (" + tomoEngine + ")</strong>\n");

    for az = azims
        fprintf ("Tomo run for: az = " + az + "\n");
        env.fgname_bl = env.DataHome + "\" + jobNameBase + az + "_BL.txt";
        env.fgname_mt = env.DataHome + "\" + jobNameBase + az + "_MT.txt";

        if tomoEngine == "straight"
            tomoSliceRun (az, geom, env, jobNameBase);
        else
            tomoSliceRunPyGIMLi (az, geom, env, jobNameBase);
        end
    end

    fprintf ('---------------------------------------------------------------------------\n');
    slid = slid + 1;
    fprintf ("Tomography for monitor " + monitor + " completed. \n");
    fprintf ('---------------------------------------------------------------------------\n');
end

tend = toc();
end_time = datetime("now");
fprintf ('<strong>Launcher script ended on: </strong> %s\n', end_time);
fprintf ('<strong>Elapsed time: </strong> %s\n', end_time-start_time);
fprintf ('---------------------------------------------------------------------------\n');
diary off;

%% FUNCTIONS

function name = genJobName(s)
    name = "tomo_" + s + "_" + date + "-" + hour(now) + "-" + minute(now);
end

function cleanupDataHome(path)
    fp = fullfile(path, '*.grd');
    flist= dir(fp);
    for k = 1 : length(flist)
      fname = flist(k).name;
      ffn = fullfile(path, fname);
      delete(ffn);
    end
end
