% multilayer_omega_sweep.m
%   Calculate the approximate and exact solutions (using Fresnel)

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

interfaces = 10;
setup = {};
for i=1:interfaces
    if mod(i,2) == 1
        setup{end+1} = Medium(eps=1); 
    else
        setup{end+1} = Medium(eps=4);
    end
    setup{end+1} = Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-i+1);
end
setup{end+1} = Medium(eps=1);

mfs = Maxwell(setup);
mfs.buildBoxes(npts=20, offset=0, cheby=false);
mfs.buildRadSurfs(npts=20, cheby=false);
mfs.buildSources(npts=20, offset=0.15)
mfs.buildSurfaces(sratio=1.1);
mfs.buildProxies(npts=20, radius=1.5, fib=true);

% Create the table
o = 1:0.01:5;
omega  = zeros(1,width(o));
ferror = zeros(1,width(o));
frefl  = zeros(1,width(o));
ftrans = zeros(1,width(o));
reldiv = zeros(1,width(o));

parfor idx=1:width(o)
    mfs.setWaveform(theta=0, phi=pi, omega=o(idx)); % Set the waveform parameters
    omega(idx) = mfs.waveform.omega;
    mfs.computeMatrices(bragg=10);
    mfs.solve(method='mldivide');
    
    % Calculate Flux
    Ei_flux = mfs.getIncidentPower();
    [Ep_flux, En_flux] = mfs.getScatteredPower();
    ferror(idx) = abs(Ep_flux+En_flux-Ei_flux)/abs(Ei_flux);
    frefl(idx)  = abs(Ep_flux)/abs(Ei_flux);
    ftrans(idx) = abs(En_flux)/abs(Ei_flux);

    % Calculate whole-cell divergence
    reldiv(idx) = mfs.getDivergence(offset=0.15);
end
t = table(omega.', ferror.', frefl.', ftrans.', reldiv.', ...
    'VariableNames', {'omega', 'ferror', 'frefl', 'ftrans', 'reldiv'});
save(fullfile(parent,"data.mat"), "t");