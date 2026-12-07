function tomoSliceRun (az, geom, env, jobNameBase)

    nx=geom.grid2d.nx;
    ny=geom.grid2d.ny;
    dx=geom.grid2d.dx;
    dz=geom.grid2d.dz;
    min_x=geom.grid2d.min_x;
    min_y=geom.grid2d.min_z;
    min_z=geom.grid2d.min_v;
    max_z=geom.grid2d.max_v;

    v_init_fname = env.v_init_fname;
    velmodfname=env.velmodfname;

    [v1d_nx,v1d_ny,v1d_dx,v1d_dy,v1d_min_x,v1d_min_y,v1d_min_z,v1d_max_z,vmod1d]=grd_read(velmodfname);
    v1d=vmod1d(1,:);
    v1d(1:11)=v1d(12)*ones(1,11);
    v1d(60:end)=v1d(60)*ones(1,16);
    v1di = interp1(v1d_min_y:v1d_dy:(v1d_min_y+v1d_dy*(v1d_ny-1)), v1d, min_y:dz:(min_y+dz*(ny-1)));
    v1d = repmat(v1di',1,nx);

    grd_write(nx,ny,dx,dz,min_x,min_y,min_z,max_z,v1d',v_init_fname);
    save('.\vel\vel1d', "v1di");

    velfname = v_init_fname;

    % Tomography.exe writes its own log.txt via a hardcoded fopen("log.txt",
    % "at") in the solver (Solver_Tomo_RP/Tomography/tomo2D/.../c_func.cpp) -- not
    % configurable via arguments -- relative to ITS OWN cwd, which it
    % inherits from this MATLAB process. cd into this engine's job folder
    % (env.JobHome, e.g. jobs\tomo_TTfull_straight) for the duration of each
    % system() call so that log lands alongside this run's .grd output
    % instead of at the pipeline root, then cd back. All arguments passed to
    % the exe are made absolute first (via basePwd, captured before any cd)
    % so they still resolve correctly once the exe's cwd has changed.
    basePwd = string(pwd);
    tomoExecAbs = toAbs(basePwd, env.TomoExec);
    velfnameAbs = toAbs(basePwd, velfname);
    jobHomeAbs  = toAbs(basePwd, env.JobHome);

    fgname   = toAbs(basePwd, env.fgname_bl);
    ofname = toAbs(basePwd, env.DataHome + "\" + jobNameBase + az + "_BL.grd");
    syscmdString = tomoExecAbs + " " + fgname + " " + velfnameAbs + " " + ofname + " 60 500";
    cd(jobHomeAbs);
    [~, ~] = system(syscmdString);
    cd(basePwd);

    fgname   = toAbs(basePwd, env.fgname_mt);
    ofname = toAbs(basePwd, env.DataHome + "\" + jobNameBase + az + "_MT.grd");
    syscmdString = tomoExecAbs + " " + fgname + " " + velfnameAbs + " " + ofname + " 60 500";
    cd(jobHomeAbs);
    [~, ~] = system(syscmdString);
    cd(basePwd);

end

function p = toAbs(basePwd, p)
    % Returns p unchanged if already absolute (drive-letter "C:\..." or UNC
    % "\\server\..."), otherwise prefixes basePwd. Callers in this codebase
    % use both conventions for env.DsHome/env.TomoExec/etc. ("." for
    % production S0*.m scripts, an absolute pipelineRoot for tests\*.m), so
    % this keeps tomoSliceRun.m correct in a cd-around-the-exe-call either way.
    p = string(p);
    c = char(p);
    isAbsolute = (length(c) >= 2 && c(2) == ':') || startsWith(p, "\\");
    if ~isAbsolute
        p = basePwd + "\" + p;
    end
end
