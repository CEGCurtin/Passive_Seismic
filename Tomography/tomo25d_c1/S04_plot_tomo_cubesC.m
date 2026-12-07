
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                         %
%   STEP 04: PLOTTING SCRIPT (2.5Dc)                                      %
%   - Operates purely on the interpolated cube produced by S02,           %
%      independent of how the .grd azimuth slices behind it were produced.%
%   - Survey data (misc/, picks/) are local copies                        %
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

tomoEngine = "multiscale";   % "straight" | "curved" | "multiscale"
                              % NOTE: must match whatever S01/S02 were run with,
                              % since it selects which job folder to read from.
switch tomoEngine
    case "straight";   engineTag = "_straight";
    case "curved";     engineTag = "_curved";
    case "multiscale"; engineTag = "_multiscale";
end

%% DEFINE AND ADD PATHS

dsHome = pwd;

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

%% LOAD FIRST-BREAK PICKS

pathPreset = 0; % for raw picks with no smoothing

picsOutPath = "..\..\..\delivery\";

pickName_bl  = fullfile(dsHome, "picks", "full", "s_line" + Baseline + "_full_FBPICK.txt");
pickName_mt1 = fullfile(dsHome, "picks", "full", "s_line");
pickName_mt3 = "_full_FBPICK.txt";
env.TomoHome = ".";
env.JobHome  = env.TomoHome + "\jobs\tomo_TTfull" + engineTag;
jobDirBase  = "tomo_TTfull_monitor_";

if (pathPreset)
    pickName_bl  = fullfile(dsHome, "picks", "sm5x5x5", "s_line2_sm5.txt");
    pickName_mt1 = fullfile(dsHome, "picks", "sm5x5x5", "s_line");
    pickName_mt3 = "_sm5.txt";
    env.TomoHome = ".";
    env.JobHome  = env.TomoHome + "\jobs\tomo_TTsm5" + engineTag;
    jobDirBase   = "tomo_TTsm5_monitor_";
end

% log_tomo.txt lives alongside this engine's job output (jobs\tomo_TTfull
% <engineTag>\).
diary(fullfile(dsHome, env.JobHome, "log_matlab.txt"));
start_time = datetime("now");
fprintf ('<strong>Plotting started on: </strong> %s\n', start_time);
fprintf ('---------------------------------------------------------------------------\n');

%% LOAD MISC FILES

fault = readtable(fullfile(dsHome, "misc", "Brumbys_Fault.xlsx"), 'VariableNamingRule', 'preserve');
ptab = readtable(pickName_bl, 'VariableNamingRule', 'preserve');
mlogs = readtable(fullfile(dsHome, "misc", "Sline_inj_logs.xlsx"), 'VariableNamingRule', 'preserve');
Snames = dictionary(mlogs.Sline, mlogs.Survey_code);
Sdates = dictionary(mlogs.Sline, mlogs.Date);
Stitls = dictionary(mlogs.Sline, mlogs.title);

%% DEFINE GEOMETRY PARAMETERS

geom = readtable(pickName_bl); % from baseline
rx = geom.REC_X;
ry = geom.REC_Y;

x0=657674;
y0=5733833;
z0=-46;
elev_zero=-46;

rx = rx - x0;
ry = ry - y0;
rz = zeros(size(rx));

xw0 = 119.2;
yw0 = 64.3;
zw0 = 4.7;
rw_sou=[xw0 yw0 zw0];

xwE=657782 - x0;
ywE=5733876 - y0;
zwE=124;

br3_inj_x = [657770.6292  657770.6292] - x0; % Something wrong with coordinates
br3_inj_y = [5733883.7352 5733883.7352] - y0;
br3_inj_z = [-42 58] - elev_zero;

xi=br3_inj_x(1);
yi=br3_inj_y(1);

fault = fault(441:end, :);
fault.X=fault.X - x0;
fault.Y=fault.Y - y0;
fault.Z=-fault.Z- elev_zero;

%% PLOTS

for monitor = Monitors_List
    jobHome = env.JobHome + "\" + jobDirBase + monitor;
    foutn   = ".\cube_" + jobDirBase + monitor;
    pout    = picsOutPath + "tomo_TTfull" + engineTag + "\"+ jobDirBase + monitor + "\pics";
    
    cd (jobHome);
    load (foutn);

    % create job directory
    if ~exist(pout, 'dir')
        mkdir(pout)
    end

    f=figure('units','normalized','outerposition',[0 0 1 1]);
    p1 = plot3 (rx, ry, rz, '.');%zeros(1, length(rx)), '.');
    hold on

    R = (X-xi).*(X-xi) + (Y-yi).*(Y-yi) - (90-Z).*(90-Z);

    % i1 =((vd>-0.12) == (vd < -0.05)) & Z>5;
    i1 =((vd>-0.120) == (vd < -0.05)) & Z>3 & R<0 & Z<90 & X>70 & X<130; % for straight
    i1 =((vd>-0.100) == (vd < -0.025)) & Z>3 & R<0 & Z<90 & X>70 & X<130; % for curved

    scatter3(X(i1), Y(i1), Z(i1), 64, -vd(i1), 'filled'); set(gca, 'Zdir', 'normal'); colorbar
    f.CurrentAxes.ZDir = 'Reverse';
    axis equal;
    hold on

    %plot source and injection wells
    p2 = plot3 ([xw0 xwE], [yw0 ywE], [zw0 zwE], 'Color', 'black', 'LineWidth', 5);
    %plot3 (xwE, ywE, zwE, '*r');
    p3 = plot3 (br3_inj_x, br3_inj_y, br3_inj_z, 'Color', '#ffc000', 'LineWidth', 5);
    % p4 = plot3 (br3_inj_x, br3_inj_y, [77 87], 'Color', 'blue', 'LineWidth', 10);
    %plot fault
    shp = alphaShape(fault.X, fault.Y, fault.Z);
    shp.Alpha = shp.criticalAlpha('one-region') * 1.5;   % tune to avoid holes vs. over-filling
    p5 = plot(shp, 'FaceColor', 'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');

    leg=legend([p1 p2 p3 p5],{'Geophone array', 'Brumbys-1 (Source well)', 'Brumbys-3 (Injection well)', 'Brumbys fault'});
    % leg.Position = [0.85    0.65    0.05    0.15];
    leg.Position = [0.18 0.22 0.05 0.15]; % lower-left inside axes

    %plot rays
    rax = ptab.REC_X;
    ray = ptab.REC_Y;
    k = convhull(rax, ray);
    % for iii = 1:size(k, 1)
    %     rayx = [rax(k(iii))-x0 xwE];
    %     rayy = [ray(k(iii))-y0 ywE];
    %     rayz = [0 zwE];
    %     plot3 (rayx, rayy, rayz, 'Color', 'cyan', 'LineWidth', 0.5);
    % end
    % for iii = 1:size(ptab, 1)
    %     if (ptab.SOU_SLOC(iii)==90)
    %         rayx = [ptab.REC_X(iii)-x0 xwE];
    %         rayy = [ptab.REC_Y(iii)-y0 ywE];
    %         rayz = [ptab.REC_ELEV(iii)-elev_zero zwE];
    %         plot3 (rayx, rayy, rayz, 'Color', 'cyan', 'LineWidth', 0.5);
    %     end
    % end


    campos = [-876.5993 -305.3282 -109.4672];
    campos = [-486.7033 -685.2104 -328.4672];
    campos = [653.5077 -876.1148 -312.4547];
    campos = [690.7740 -905.7968 -140.8840];
    f.CurrentAxes.CameraPosition = campos;
    set(groot,'defaultAxesFontSize',14);
    xticks([50 75 100 125 150 175]);
    yticks([0 25 50 75 100 125 150]);

    xlim([50 175]);
    ylim([0 150]);
    % new limits
    xlim([-5 180]); ylim([-40 150]); zlim([0 110]);
    clim([0.025 0.1]);

    ylabel('Y (m)', 'FontSize', 24);
    xlabel('X (m)', 'FontSize', 24);
    zlabel('Z (m)', 'FontSize', 24);

    title({string(Stitls(monitor)) + " t", Snames(monitor) + " Vp difference (km/s) Date: " + string(Sdates(monitor))}, 'FontSize', 32);
    grid on

    ax=gca;
    ax.FontSize = 20;
    saveas (f, pout + "\" + jobDirBase + monitor, 'png');

    cd("..\..\..\")
end

tend = toc();
end_time = datetime("now");
fprintf ('<strong>Plotting script ended on: </strong> %s\n', end_time);
fprintf ('<strong>Elapsed time: </strong> %s\n', end_time-start_time);
fprintf ('---------------------------------------------------------------------------\n');
diary off;
