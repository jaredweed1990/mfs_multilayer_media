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
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,pi/4,0), zpos=0), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,pi/3,0), zpos=-1), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,pi/4), zpos=-2), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,0,pi/3), zpos=-3), ...
             Medium(eps=1)});
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=4);
c.buildSources(npts=30, offset=0.15, orient='weingarten', theta=0);
c.buildSurfaces(sratio=1.1, theta=0);
c.buildBoxes(npts=30);
c.buildProxies(npts=30, radius=1.5);
c.buildRadSurfs(npts=20);

% Solve
c.computeMatrices(bragg=10);
c.solve(method='mldivide');

% Flux
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('Incident power   = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power  = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Absolute error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
fprintf('Wave reflected   = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
clear Ei_flux Ep_flux En_flux

% Divergence
%div = c.getDivergence(npts=100, offset=0.15, dh=1e-4);
%fprintf('Divergence = %e\n', div);

%% Plot
%c.draw(proxies=false, boxes=false, radsurfs=false, waveform=false, components=true);
[~,approx] = c.evaluateVPlane(axis="Y", lim=[-1.5, 1.5], dh=0.05, slice=0);
approx=approx(:,:,2);
figure;
chart = tiledlayout(1,1,'Tilespacing', 'tight', 'Padding', 'compact');
title(chart, "Solution in Two Dimensions (y=0)");
labels = ["Approximate Total Solution"];
data   = {approx};
nexttile(chart); title(labels(1));
hold on
xmesh = linspace(-1.5, 1.5, height(data{1}));
ymesh = linspace(c.bottom(), c.top(), width(data{1}));
[xt,yt] = meshgrid(xmesh, ymesh);
s=pcolor(xt, yt, real(data{1})');
s.FaceColor='interp';
s.EdgeColor='none';
%imagesc([-1.5, 1.5], [c.bottom(), c.top()], real(data{1})'); 
for j=1:c.nsurf
    plot(linspace(-1.5,1.5,100),c.surfaces{j}.fz(x, 0),'k','LineWidth',1);
end
xlabel('x'); ylabel('z');
axis equal; axis tight;
colormap('jet');
colorbar;

%% Plot the cell
%total = scat;
idx = 2; % 1=x, 2=y, 3=z

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf, npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[c.bottom()];
fields = ["$F_x$", "$F_y$", "$F_z$"];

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


%% Define MFS cell and Waveform
fprintf('\nProblem Definition\n------------------\n')

% Define the fixed cell features (flat, single interface)
d = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0,1,1,0,0), zpos=0), ...
             Medium(eps=1)});
d.setWaveform(theta=0, phi=9*pi/10, omega=4);
d.buildSources(npts=20, offset=0.15, orient='weingarten');
d.buildSurfaces(sratio=1.1);
d.buildBoxes(npts=20);
d.buildProxies(npts=20, radius=1.5);
d.buildRadSurfs(npts=20);
d.draw(proxies=false, boxes=false, radsurfs=false, waveform=false, components=true);
%d.computeMatrices(bragg=10);
%d.solve(method='mldivide');

%% Calculate flux errors
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('\nFlux Data 1\n---------\n');
fprintf('Incident power   = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power  = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Absolute error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
fprintf('Wave reflected   = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
clear Ei_flux Ep_flux En_flux

% Ei_flux = d.getIncidentPower();
% [Ep_flux, En_flux] = d.getScatteredPower();
% fprintf('\nFlux Data 2\n---------\n');
% %fprintf('Incident power   = %.12f W/m^2\n', abs(Ei_flux));
% %fprintf('Scattered power  = %.12f W/m^2\n', abs(Ep_flux + En_flux));
% fprintf('Relative error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
% fprintf('Absolute error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
% %fprintf('Wave reflected   = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
% %fprintf('Wave transmitted = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
% clear Ei_flux Ep_flux En_flux






%% Define MFS cell and Waveform
fprintf('\nProblem Definition\n------------------\n')

% Define the fixed cell features (flat, single interface)
d = Helmholtz({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,0,1,0,0), zpos=0), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,0,1,0,0), zpos=0), ...
             Medium(eps=2)
             });


%% Build cell components
fprintf('\nSkeletonization Scheme\n----------------------\n')
d.setWaveform(theta=0, phi=9*pi/10, omega=4);
d.buildSources(npts=20, offset=0.15, outward=true)
d.buildSurfaces(sratio=1.1);
d.buildBoxes(npts=20, offset=0, cheby=false);
d.buildProxies(npts=20, radius=1.5, fib=true);
d.buildRadSurfs(npts=20, cheby=false);
%c.draw(proxies=false);


%% Calculate component matrices
fprintf('\nComponent Matrices\n------------------\n')
d.computeMatrices(bragg=10);


%% Solve MFS coefficients
fprintf('\nCoefficients\n------------\n')
d.solve(method='mldivide');


%% Point test
point = [0.25, 0, 0.25];
[~, approx] = c.evaluateAt(point);
fprintf('\nTest Point');
fprintf('\n------------------\n');
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('x appro: (%.12f)+1i*(%.12f)\n', real(approx(1)), imag(approx(1)));
fprintf('y appro: (%.12f)+1i*(%.12f)\n', real(approx(2)), imag(approx(2)));
fprintf('z appro: (%.12f)+1i*(%.12f)\n', real(approx(3)), imag(approx(3)));
clear point approx


%% Point test
point = [0.25, 0, -0.25];
[~, approx] = c.evaluateAt(point);
fprintf('\nTest Point');
fprintf('\n------------------\n');
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('x appro: (%.12f)+1i*(%.12f)\n', real(approx(1)), imag(approx(1)));
fprintf('y appro: (%.12f)+1i*(%.12f)\n', real(approx(2)), imag(approx(2)));
fprintf('z appro: (%.12f)+1i*(%.12f)\n', real(approx(3)), imag(approx(3)));
clear point approx


%% Fresnel's Equation Test
point = [0, 0, 0.25];
[~, exact]  = d.evaluateAt(point);
[~, approx] = c.evaluateAt(point);
fprintf('\nHelmholtz Comparison');
fprintf('\n------------------\n');
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('y appro: (%.12f)+1i*(%.12f)\n', real(approx(2)), imag(approx(2)));
fprintf('y exact: (%.12f)+1i*(%.12f)\n', real(exact(2)), imag(exact(2)));
fprintf('Real error: %e\n', abs(real(approx(2)-exact(2))));
clear point approx exact


%% Fresnel's Equation Test
point = [0, 0, -0.25];
[~, exact]  = d.evaluateAt(point);
[~, approx] = c.evaluateAt(point);
fprintf('\nHelmholtz');
fprintf('\n------------------\n');
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('y appro: (%.12f)+1i*(%.12f)\n', real(approx(2)), imag(approx(2)));
fprintf('y exact: (%.12f)+1i*(%.12f)\n', real(exact(2)), imag(exact(2)));
fprintf('Real error: %e\n', abs(real(approx(2)-exact(2))));
clear point approx exact


%% Calculate flux errors
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('\nFlux Data\n---------\n');
fprintf('Incident power   = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power  = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Absolute error   = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux));
fprintf('Wave reflected   = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));
clear Ei_flux Ep_flux En_flux


%% Plot Fresnel Plane Error
fprintf('\nPlotting Plane Error\n----------------\n')
[~,approx] = c.evaluateVPlane(axis="Y", lim=[-1.5, 1.5], dh=0.03, slice=0);
[~,exact] = c.evaluateFresnelPlane(axis="Y", lim=[-1.5, 1.5], dh=0.03, slice=0);
approx=approx(:,:,2); exact=exact(:,:,2);
diff = exact - approx;
figure;
chart = tiledlayout(1,3,'Tilespacing', 'tight', 'Padding', 'compact'); tile=zeros(1,3);
title(chart, "Solution Error in Two Dimensions (y=0)");
subtitle(chart, sprintf("Absolute Mean Error: %d", mean(diff, "all")));
labels = ["Approximate Total Solution", "Exact Total Solution", "Solution Error"];
data   = {approx, exact, diff};
for i=1:3
    tile(i) = nexttile(chart); title(labels(i));
    hold on
    imagesc([-1.5, 1.5], [c.bottom(), c.top()], real(data{i})'); 
    yline(c.surfaces{1}.intf.zpos); xlabel('x'); ylabel('z');
    axis equal; axis tight;
    colormap(tile(i), 'jet');
end
colorbar(tile(i), 'eastoutside');


%% Interior divergence
div = c.getDivergence(npts=500, offset=0.15, dh=1e-4);
fprintf('Divergence = %e\n', div);


%% Generate volume data to plot volumetric slices in the domain
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.1, magnetic=false);
total = inc + scat;

%% Plot the cell
idx = 2; % 1=x, 2=y, 3=z

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf, npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[c.bottom()];
fields = ["$F_x$", "$F_y$", "$F_z$"];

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