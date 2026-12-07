function tomo25DSetup (fbp_fname_BL, azmd, geom, env)
    
    az_deg = azmd; %degree
    
    npoints2d=100;
    dx2d=geom.g2d.dx;
    
    fgname=env.fgname;
    % fmname=env.fmname;
    pickConstDelay = env.pickConstDelay ;
    
    x0=657674;
    y0=5733833;
    elev_zero=-46;
    
    xw0 = 119.2;
    yw0 = 64.3;
    zw0 = 4.7;
    rw_sou=[xw0 yw0 zw0];
    
    iwx=657736.60;
    iwy=5733913.40;
    iwz=-44.50;
    rw_inj=[iwx iwy iwz] - [x0 y0 elev_zero];
    
    pb=readtable(fbp_fname_BL);
    pb(find(pb.REC_X==0),:)=[];
    
    
    %%
    pb.REC_X=pb.REC_X-x0;
    pb.SOU_X=pb.SOU_X-x0;
    pb.REC_Y=pb.REC_Y-y0;
    pb.SOU_Y=pb.SOU_Y-y0;
    pb.REC_ELEV=pb.REC_ELEV - elev_zero;
    pb.SOU_ELEV=pb.SOU_ELEV - elev_zero;
    
    area=[  0 0;
            22.4 125.6;
            175.1 98.4;
            152.7 -26.9];
    
    if (env.cablesOnly == true)
        area=[  5.4  29.7;
               18.1 101.0;
              174.0  74.0;
              160.0   2.0];
        area=[  5.4   29.7;
                17.8  99;
                173   71;
                160    2];
    end
    
    az = pi*az_deg/180.0;
    
    esou = [pb(end,:).SOU_X pb(end,:).SOU_Y pb(end,:).SOU_ELEV] - [xw0 yw0 zw0];
    
    e2dx = [cos(pi/2 - az) sin(pi/2 - az) 0];
    e2dz = esou - (e2dx*esou')*e2dx; e2dz = e2dz./vecnorm(e2dz);
    en = cross(esou, e2dx);
    en = en./vecnorm(en);
    
    rec2d_xyz = [(-npoints2d):dx2d:npoints2d]'*e2dx + rw_sou;
    rec2d_xyz(~inpolygon(rec2d_xyz(:,1), rec2d_xyz(:,2), area(:,1), area(:,2) ),:) = []  ;
    
    
    % figure; plot(pb.REC_X, pb.REC_Y, '.'); hold on; plot(area(:,1), area(:,2))
    % plot (rec2d_xyz(:,1), rec2d_xyz(:,2), '.r');
    % plot (xw0, yw0, '*', 'Color', 'black');
    % return
    warning('off');
    SI = scatteredInterpolant(pb.REC_X,pb.REC_Y,pb.REC_ELEV);
    warning('on');

    rec2d_xyz(:,3) = SI(rec2d_xyz(:,1),rec2d_xyz(:,2));
    
    fgou = fopen(fgname, 'w');
    fprintf(fgou, "soux souy recx recy fbpick");
    fclose(fgou);
    
    TT2d=[];
    for ssid = (env.ssidStart):(env.ssidEnd)
        %TT2d(souid,:) = interp2(X,Y,TT(souid,:),rec2d_xyz(:,1),rec2d_xyz(:,2));
        rx = pb.REC_X(find(pb.SOU_SLOC==ssid));
        ry = pb.REC_Y(find(pb.SOU_SLOC==ssid));
        pc = pb.PICK1(find(pb.SOU_SLOC==ssid));
        sx = pb.SOU_X(find(pb.SOU_SLOC==ssid));
        sy = pb.SOU_Y(find(pb.SOU_SLOC==ssid));
        sz = pb.SOU_ELEV(find(pb.SOU_SLOC==ssid));
    
        SI = scatteredInterpolant(rx,ry,pc);
        TT2d = SI(rec2d_xyz(:,1),rec2d_xyz(:,2)) + pickConstDelay;
        
        % rec2d_xz = proj3to2(rec2d_xyz, rw_sou, [e2dx; e2dz; en]);
        % sou2d_xz = proj3to2(repmat([sx(1), sy(1), sz(1)], size(rec2d_xz, 1), 1), rw_sou, [e2dx; e2dz; en]);
        rec2d_xz = proj3to2_v01(rec2d_xyz, rw_sou, [e2dx; e2dz; en]);
        sou2d_xz = proj3to2_v01(repmat([sx(1), sy(1), sz(1)], size(rec2d_xz, 1), 1), rw_sou, [e2dx; e2dz; en]);
        writematrix([sou2d_xz rec2d_xz TT2d], fgname, 'WriteMode','append', 'Delimiter', ' ');
        % writematrix([sou2d_xz rec2d_xz TT2d rx ry sx sy sz ssid], fgname, 'WriteMode','append', 'Delimiter', ' ');
    end
    
    function v2d = proj3to2 (v, o2d, e2d)
        v = v - o2d;
        en=e2d(3,:);
        v2d = [];
        v2d(:,1) = (v - (v*en')*en)*e2d(1,:)';
        v2d(:,2) = (v - (v*en')*en)*e2d(2,:)';
        
    end
    
    function v2d = proj3to2_v01 (v, o2d, e2d)
        v = v - o2d;
        en=e2d(3,:);
        C = e2d';
        Cinv = C\eye(3);
        v2d = Cinv*v';
        v2d = v2d(1:2,:)';
    end
    
    function a = getAzimuth2Points(r1, r2)
        x = r2(1)-r1(1);
        y = r2(2)-r1(2);
        e = [x y]; 
        a = atan(y/x);
        a=180*a/pi;
        a=90-a;
        if (x<0) a=a+180; end
        if (x==0 && y<0) a=180; end
    end
end