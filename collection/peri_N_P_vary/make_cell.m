% DemoHelmholtz2D.m
%   Calculates the general case of a scattering electric field onto a 
%   series quasi-periodic sound-hard layered interfaces using the Method 
%   of Fundamental Solutions (MFS) with Maxwell's time-harmonic equations. 
%   Adjustable variables can be found under the Formulation section
%

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');

% Note:
%   This current formulation allows for varying interfaces to be used
%   across multiple layers using the predefined functions found under 
%   the /funcs folder. Define which style of function(s) to use for the
%   given layer using the variable vars.funcs.
%
% If a dirichlet boundary condition is desired, omit the final Interface
% when constructing the MFS cell.
%
% Last Modified: 12/08/2025
% Author: Jared M. Weed
%
% Assumptions:
%   The cell is of unit width centered on 0 [-0.5, 0.5].
%   The cell radiation boundaries are unit offset.
%   The grating of the volumetric solution is set to be 20ppu.
%   The maximum Bragg order for Rayleigh scattering is 10th order.

%% Define MFS cell and Waveform
fprintf('\nProblem Definition\n------------------\n')

% Define the fixed cell features (flat, single interface)
c = Helmholtz({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,0,0,0), zpos=0), ...
             Medium(eps=4)});
c.setWaveform(theta=0, phi=9*pi/10, omega=4);
c.buildSources(npts=50, offset=0.15, orient='weingarten', theta=0);
c.buildSurfaces(sratio=1.1, theta=0);
c.buildBoxes(npts=30);
c.buildProxies(npts=50, radius=1.5, fib=true);
c.buildRadSurfs(npts=20);

% Solve
c.computeMatrices(bragg=10);
c.solve(method='mldivide');

%% Flux - Sanity Check
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('Incident power   = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power  = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Absolute error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
fprintf('Wave reflected   = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
clear Ei_flux Ep_flux En_flux

%% Generate volume data to plot volumetric slices in the domain
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.05);
total = inc + scat;

%% Plot the cell
idx = 2; % 1=x, 2=y, 3=z

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf, npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[c.bottom()];
fields = ["$E_x$", "$E_y$", "$E_z$"];

% Generate the plots
fig = figure;
for i=-1:1
    for j=-1:1
        hold on
        for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
        hold on
        phase = c.waveform.phaseAt(i,j);
        h = slice(mesh.X+i, mesh.Y+j, mesh.Z, real(phase*total(:,:,:,idx)), xs, ys, zs);
        set(h, 'EdgeColor', 'none');      
    end
end
title("Total Field " + fields(idx) + " for $\theta$=" + c.waveform.theta + ...
             " and $\phi$=" + c.waveform.phi, 'interpreter', 'latex', 'fontsize', 16);
xlabel('x'); ylabel('y'); zlabel('z'); 
view([45,25]); axis tight; axis equal;
colormap jet;
limit = max(abs(real(total(:))));
clim([-limit, limit])
colorbar;