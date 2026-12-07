function tomoSliceRunPyGIMLi (az, geom, env, jobNameBase)
    % Drop-in replacement for tomoSliceRun.m (same call signature).
    %
    % tomoSliceRun.m shells out to the straight-ray Tomography.exe solver.
    % This instead shells out to whichever pyGIMLi script env.PyTomoScript
    % points at:
    %   - Solver_PyGIMLi\run_tomography_curved_grd.py     ("curved": single
    %     grid, one TravelTimeManager.invert() call at the final resolution)
    %   - Solver_PyGIMLi\run_tomography_multiscale_grd.py ("multiscale":
    %     coarse->fine stages, warm-started between stages via
    %     env.pg.cellSizes; see that script's own docstring)
    % Both write a byte-compatible .grd on the exact geom.grid2d pixel grid,
    % so downstream S02/S03/S04 need no changes either way.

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

    % Build the shared 1D initial velocity grid (identical to tomoSliceRun.m,
    % straight-ray variant) -- same starting model for both variants.
    [v1d_nx,v1d_ny,v1d_dx,v1d_dy,v1d_min_x,v1d_min_y,v1d_min_z,v1d_max_z,vmod1d]=grd_read(velmodfname);
    v1d=vmod1d(1,:);
    v1d(1:11)=v1d(12)*ones(1,11);
    v1d(60:end)=v1d(60)*ones(1,16);
    v1di = interp1(v1d_min_y:v1d_dy:(v1d_min_y+v1d_dy*(v1d_ny-1)), v1d, min_y:dz:(min_y+dz*(ny-1)));
    v1d = repmat(v1di',1,nx);

    grd_write(nx,ny,dx,dz,min_x,min_y,min_z,max_z,v1d',v_init_fname);
    save('.\vel\vel1d', "v1di");

    velfname = v_init_fname;

    pg = env.pg;

    fgname = env.fgname_bl;
    ofname = env.DataHome + "\" + jobNameBase + az + "_BL.grd";
    runPyGIMLiSlice(env, fgname, velfname, ofname, nx, ny, dx, dz, min_x, min_y, az, pg);

    fgname = env.fgname_mt;
    ofname = env.DataHome + "\" + jobNameBase + az + "_MT.grd";
    runPyGIMLiSlice(env, fgname, velfname, ofname, nx, ny, dx, dz, min_x, min_y, az, pg);

end

function runPyGIMLiSlice(env, fgname, velfname, ofname, nx, ny, dx, dz, min_x, min_z, az, pg)
    % Build the command with sprintf so literal double-quotes (needed around
    % paths, in case any contain spaces) don't need fragile "" escaping.
    syscmdString = sprintf(['"%s" "%s" --geom-file "%s" --out "%s" ' ...
        '--nx %d --ny %d --dx %g --dz %g --min-x %g --min-z %g ' ...
        '--vel-init-grd "%s" --secnodes %d --lam %g --zweight %g --azimuth %d'], ...
        env.PythonExec, env.PyTomoScript, fgname, ofname, ...
        nx, ny, dx, dz, min_x, min_z, ...
        velfname, pg.secnodes, pg.lam, pg.zweight, az);

    % Multi-scale stage cell sizes (coarsest first), e.g. env.pg.cellSizes =
    % [8 4 2]. Optional -- if unset/empty, run_tomography_grd.py auto-builds
    % a coarse->fine chain ending at dx.
    if isfield(pg, 'cellSizes') && ~isempty(pg.cellSizes)
        syscmdString = syscmdString + " --cell-sizes" + sprintf(' %g', pg.cellSizes);
    end

    [status, cmdout] = system(syscmdString);
    if status ~= 0
        fprintf('%s\n', cmdout);
        error("tomoSliceRunPyGIMLi: run_tomography_grd.py failed (az=%d, exit=%d): %s", az, status, fgname);
    end
    if env.pgVerboseLog
        fprintf('%s\n', cmdout);
    end
end
