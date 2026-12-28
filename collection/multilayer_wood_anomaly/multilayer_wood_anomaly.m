% multilayer_N_P_vary.m
%   Calculate the approximate and exact solutions (using Fresnel)
%   when varying both N and P in the flat two-layer cell

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

% Define 5 interfaces (6 layers)
wood = 2.760773063283468; % Polar angle to great Wood Anomaly for m=1, n=0

% Define the fixed cell features (flat, single interface)
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=0), ...
             Medium(eps=2), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-1), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-2), ...
             Medium(eps=2), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-3), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-4), ...
             Medium(eps=2)});
c.setWaveform(theta=0, phi=wood, omega=10);
c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);

% Set the conditions for traversing source/proxy counts
srcs   = 5:1:50;
prxs   = 5:1:50;
srcmax = srcs(end);
prxmax = prxs(end);

point1 = [0, 0,  0.25]; % Above the interface
point2 = [0, 0, -0.25]; % Layer 2
point3 = [0, 0, -1.25]; % Layer 3
point4 = [0, 0, -2.25]; % Layer 4
point5 = [0, 0, -3.25]; % Layer 5
point6 = [0, 0, -4.25]; % Layer 6

% Create the table
columns = {'phi', 'theta', 'omega', ...
           'nsrfpts', 'nsrcpts', 'nboxpts', 'nprxpts', 'nradpts', 'offset', ...
           'memsize', 'ctime', 'stime', ...
           'point1', 'point2', 'point3', ...
           'point4', 'point5', 'point6', ...,
           'ferror', 'frefl', 'ftrans', ...,
           'reldiv'};
h = width(srcs)+width(prxs)-1;
w = width(columns);
t = array2table(nan(h,w), 'VariableNames', columns);
t.point1=cell(h,1);
t.point2=cell(h,1);
t.point3=cell(h,1);
t.point4=cell(h,1);
t.point5=cell(h,1);
t.point6=cell(h,1);
idx = 1;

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

        % Calculate solutions
        [~, approx]= c.evaluateAt(point1);
        t.point1(idx) = {approx};
        [~, approx]= c.evaluateAt(point2);
        t.point2(idx) = {approx};
        [~, approx]= c.evaluateAt(point3);
        t.point3(idx) = {approx};
        [~, approx]= c.evaluateAt(point4);
        t.point4(idx) = {approx};
        [~, approx]= c.evaluateAt(point5);
        t.point5(idx) = {approx};
        [~, approx]= c.evaluateAt(point6);
        t.point6(idx) = {approx};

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