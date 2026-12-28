% multilayer_high_layer.m
%   Calculate the approximate and exact solutions (using Fresnel)

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

%% Define number of interfaces
interfaces = 39;
setup = {};
for i=1:interfaces
    if mod(i,2) == 1
        setup{end+1} = Medium(eps=1); 
    else
        setup{end+1} = Medium(eps=4);
    end
    setup{end+1} = Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-i+1);
end
setup{end+1} = Medium(eps=4);


%% Define the fixed cell features (flat, single interface)
c = Maxwell(setup);
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=4);
%c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildBoxes(npts=20, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);
%c.buildSources(npts=40, offset=0.15);
c.buildSources(npts=30, offset=0.15)
c.buildSurfaces(sratio=1.1);
%c.buildProxies(npts=30, radius=1.5, fib=true);
c.buildProxies(npts=20, radius=1.5, fib=true);

%% Create the table
columns = {'phi', 'theta', 'omega', ...
           'nsrfpts', 'nsrcpts', 'nboxpts', 'nprxpts', 'nradpts', 'offset', ...
           'memsize', 'ctime', 'stime', ...
           'ferror', 'frefl', 'ftrans', ...
           'reldiv'};

w = width(columns);
t = array2table(nan(1,w), 'VariableNames', columns);
idx = 1;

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

% Calculate Flux
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
t.ferror(idx) = abs(Ep_flux+En_flux-Ei_flux)/abs(Ei_flux);
t.frefl(idx)  = abs(Ep_flux)/abs(Ei_flux);
t.ftrans(idx) = abs(En_flux)/abs(Ei_flux);

% Calculate whole-cell divergence
t.reldiv(idx) = c.getDivergence(offset=0.15);

%% Calculate flux errors
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('\nFlux Data\n---------\n');
fprintf('Incident power      = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power     = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative flux error = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Absolute flux error = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
fprintf('Wave reflected      = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted    = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
clear Ei_flux Ep_flux En_flux

save(fullfile(parent,"data.mat"), "t");

%% Create the volume
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.03);
save(fullfile(parent,"scat.mat"), "scat");
save(fullfile(parent,"inc.mat"), "inc");
save(fullfile(parent,"mesh.mat"), "mesh");