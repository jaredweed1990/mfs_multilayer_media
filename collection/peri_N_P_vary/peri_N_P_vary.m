% peri_N_P_vary.m
%   Calculate the approximate and exact solutions (using Fresnel)
%   when varying both N and P in the flat two-layer cell

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

% Build a Helmholtz cell for control
d = Helmholtz({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,0,0,0), zpos=0), ...
             Medium(eps=4)});
d.setWaveform(theta=0, phi=9*pi/10, omega=4);
d.buildSources(npts=50, offset=0.15, orient='weingarten', theta=0);
d.buildSurfaces(sratio=1.1, theta=0);
d.buildBoxes(npts=30);
d.buildProxies(npts=50, radius=1.5, fib=true);
d.buildRadSurfs(npts=20);

% Define the fixed cell features (flat, single interface)
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,0,0,0), zpos=0), ...
             Medium(eps=4)});
c.setWaveform(theta=0, phi=9*pi/10, omega=4);
c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);

% Set the conditions for traversing source/proxy counts
srcs   = 5:1:50;
prxs   = 5:1:50;
srcmax = srcs(end);
prxmax = prxs(end);
upoint = [0, 0,  0.25]; % Above the interface
dpoint = [0, 0, -0.25]; % Below the interface

% Create the table
columns = {'phi', 'theta', 'omega', ...
           'nsrfpts', 'nsrcpts', 'nboxpts', 'nprxpts', 'nradpts', 'offset', ...
           'memsize', 'ctime', 'stime', ...
           'uapprox', 'uerror', 'udiv', ...
           'dapprox', 'derror', 'ddiv', ...,
           'ferror', 'frefl', 'ftrans', ...,
           'reldiv'};
h = width(srcs)+width(prxs)-1;
w = width(columns);
t = array2table(nan(h,w), 'VariableNames', columns);
t.uapprox = cell(h,1);
t.uerror  = cell(h,1);
t.dapprox = cell(h,1);
t.derror  = cell(h,1);
idx = 1;

% Solve Helmholtz first
d.computeMatrices(bragg=10);
d.solve(method='mldivide');
[~, uhelm]= d.evaluateAt(upoint);
[~, dhelm]= d.evaluateAt(dpoint);
save(fullfile(parent,"uapprox.mat"), "uhelm");
save(fullfile(parent,"dapprox.mat"), "dhelm");

% Search parameter space
for nsrcpts=srcs
    for nprxpts=prxs
        % Only search the highest index instead of full parameter space
        if nsrcpts~=srcmax && nprxpts~=prxmax; continue; end

        c.buildSources(npts=nsrcpts, offset=0.15)
        c.buildSurfaces(sratio=1.1);
        c.buildProxies(npts=nprxpts, radius=1.5, fib=true);
    
        % Save parameter data
        t.phi(idx)    = c.waveform.phi;
        t.theta(idx)  = c.waveform.theta;
        t.omega(idx)  = c.waveform.omega;
        t.offset(idx) = 0.15;

        % Save the point sizes
        t.nsrfpts(idx) = c.nsrfpts;
        t.nsrcpts(idx) = c.nsrcpts;
        t.nprxpts(idx) = c.nprxpts;
        t.nradpts(idx) = c.nradpts;
        t.nboxpts(idx) = c.nboxpts;

        % Compute matrices
        start=tic;
        c.computeAmatrix();
        c.computeBmatrix();
        c.computePmatrix();
        c.computeQmatrix();
        c.computeZmatrix();
        c.computeVmatrix();
        c.computeWmatrix(bragg=10);
        t.ctime(idx) = toc(start);
        t.memsize(idx) = c.getTotalMemSize();

        % Solve coefficients
        start=tic;
        c.solve(method='mldivide');
        t.stime(idx) = toc(start);

        % Calculate upper solution
        [~, approx]= c.evaluateAt(upoint);
        div        = c.divergenceAt(upoint);
        t.uapprox(idx) = {approx};
        t.uerror(idx)  = {abs(approx-uhelm)};
        t.udiv(idx)    = div;

        % Calculate lower solution
        [~, approx]= c.evaluateAt(dpoint);
        div        = c.divergenceAt(dpoint);
        t.dapprox(idx) = {approx};
        t.derror(idx)  = {abs(approx-dhelm)};
        t.ddiv(idx)    = div;

        % Calculate Flux
        Ei_flux = c.getIncidentPower();
        [Ep_flux, En_flux] = c.getScatteredPower();
        t.ferror(idx) = abs(Ep_flux+En_flux-Ei_flux)/abs(Ei_flux);
        t.frefl(idx)  = abs(Ep_flux)/abs(Ei_flux);
        t.ftrans(idx) = abs(En_flux)/abs(Ei_flux);

        % Calculate whole-cell divergence
        t.reldiv(idx) = c.getDivergence(offset=0.15);

        % increment
        idx = idx+1;
    end
end
save(fullfile(parent,"data.mat"), "t");