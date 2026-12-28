% biperi_dist_vary.m
%   Calculate the flux error for varying MFS distances of a bi-periodic
%   interface between two media

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

% Define the fixed cell features (flat, single interface)
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=0), ...
             Medium(eps=4)});
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=4);
c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);
c.buildProxies(npts=40, radius=1.5, fib=true); % Determined 

% Set the conditions for traversing MFS distances
srcs   = 10:2:60;
offs   = 0.02:0.01:0.3;
nOffs  = numel(offs);
nSrcs  = numel(srcs);
srfpts = zeros(nOffs, nSrcs);
srcpts = zeros(nOffs, nSrcs);
dists  = zeros(nOffs, nSrcs);
ferror = zeros(nOffs, nSrcs);
reldiv = zeros(nOffs, nSrcs);

% Search parameter space
parfor idx = 1:nOffs
    dists_row  = zeros(1, nSrcs);
    srfpts_row = zeros(1, nSrcs);
    srcpts_row = zeros(1, nSrcs);
    ferror_row = zeros(1, nSrcs);
    reldiv_row = zeros(1, nSrcs);

    for idy = 1:nSrcs
        c.buildSources(npts=srcs(idy), offset=offs(idx));
        c.buildSurfaces(sratio=1.1);

        % Save data into row buffers
        dists_row(idy)  = offs(idx);
        srfpts_row(idy) = c.nsrfpts;
        srcpts_row(idy) = c.nsrcpts;

        c.computeMatrices(bragg=10);
        c.solve();

        % Calculate Flux and Divergence
        Ei_flux = c.getIncidentPower();
        [Ep_flux, En_flux] = c.getScatteredPower();
        ferror_row(idy) = abs(Ep_flux + En_flux - Ei_flux) / abs(Ei_flux);
        reldiv_row(idy) = c.getDivergence(offset=offs(idx));
    end
    dists(idx, :)  = dists_row;
    srfpts(idx, :) = srfpts_row;
    srcpts(idx, :) = srcpts_row;
    ferror(idx, :) = ferror_row;
    reldiv(idx, :) = reldiv_row;
end

t = table(dists(:), srfpts(:), srcpts(:), ferror(:), reldiv(:), ...
          'VariableNames', {'dists', 'srfpts', 'srcpts', 'ferror', 'reldiv'});
save(fullfile(parent,"data.mat"), "t");