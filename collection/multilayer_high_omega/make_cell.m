% make_cell

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

% Define 5 interfaces (6 layers)

% Define the fixed cell features (flat, single interface)
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=0), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-1), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-2), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-3), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-4), ...
             Medium(eps=4)});
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=10);
c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);
c.buildSources(npts=40, offset=0.15)
c.buildSurfaces(sratio=1.1);
c.buildProxies(npts=30, radius=1.5, fib=true);
c.draw()

%% Calculate component matrices
fprintf('\nComponent Matrices\n------------------\n')
c.computeAmatrix();
c.computeBmatrix();
c.computePmatrix();
c.computeQmatrix();
c.computeZmatrix();
c.computeVmatrix();
c.computeWmatrix(bragg=10);
c.solve();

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



%% Generate volume data to plot slices in for Ey
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.03);

%%
idx = 1;
field = inc + scat;
fig = figure;

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf,npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[c.bottom()];

% Field
%clim = max(abs(field(:)));
for i=-1:1
    for j=-1:1
        hold on
        for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
        phase = (c.waveform.phase(1)^i)*(c.waveform.phase(2)^j);
        hold on
        h = slice(mesh.X+i, mesh.Y+j, mesh.Z, real(phase*field(:,:,:,idx)), xs, ys, zs);
        set(h, 'EdgeColor', 'none');      
    end
end
xlabel('x'); ylabel('y'); zlabel('z'); 
view([61,14]); axis tight; axis equal;
colormap jet;
colorbar;
set(gca, 'FontSize', 20, 'FontWeight', 'bold');
title("$\Re({E_x})$", 'interpreter', 'latex', 'fontsize', 30);
clim([-3,3])


savefig(sprintf('3dmesh' + string(idx) + '.fig'));