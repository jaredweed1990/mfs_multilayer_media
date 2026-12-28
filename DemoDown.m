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
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=0), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-1), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-2), ...
             Medium(eps=4), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-3), ...
             Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=-4), ...
             });
%% Build cell components
fprintf('\nSkeletonization Scheme\n----------------------\n')
c.setWaveform(theta=pi/4, phi=10*pi/10, omega=4);
c.buildSources(npts=20, offset=0.15);
c.buildSurfaces(sratio=1.1);
c.buildBoxes(npts=20, offset=0, cheby=false);
c.buildProxies(npts=20, radius=1.5, fib=true);
c.buildRadSurfs(npts=15, cheby=false);
c.draw(proxies=false);


%% Calculate component matrices
fprintf('\nComponent Matrices\n------------------\n')
c.computeMatrices(bragg=10);


%% Solve MFS coefficients
fprintf('\nCoefficients\n------------\n')
c.solve(method='mldivide');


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


%% Calculate interior divergence
c.getInteriorDivergence(npts=50, offset=0.12, dh=1e-4)

%% Display the memory footprint of each component matrix
fprintf('\nMemory Footprint\n----------------\n')
fprintf('A [%.3fMB]\n', cellMBytes(c.Amat));
fprintf('B [%.3fMB]\n', cellMBytes(c.Bmat));
fprintf('C [%.3fMB]\n', cellMBytes(c.Cmat));
fprintf('Q [%.3fMB]\n', cellMBytes(c.Qmat));
fprintf('Z [%.3fMB]\n', cellMBytes(c.Zmat));
fprintf('V [%.3fMB]\n', cellMBytes(c.Vmat));
fprintf('W [%.3fMB]\n', cellMBytes(c.Wmat));


%% Fresnel's Equation Test
point = [0, 0, 0.25];
%[~, exact]  = c.evaluateFresnelAt(point);
[~, approx] = c.evaluateAt(point);
fprintf('\nFresnel Scattering');
fprintf('\n------------------\n');
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('y appro: (%.12f)+1i*(%.12f)\n', real(approx(2)), imag(approx(2)));
%fprintf('y exact: (%.12f)+1i*(%.12f)\n', real(exact(2)), imag(exact(2)));
fprintf('Real error: %e\n', abs(real(approx(2)-exact(2))));
clear point approx exact


%% Generate volume data to plot volumetric slices in the domain
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.05);
total = inc + scat;

%% Plot the cell
idx = 2; % 1=x, 2=y, 3=z

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf,npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[c.bottom()];
fields = ["$E_x$", "$E_y$", "$E_z$"];

% Generate the plots
fig = figure;
for i=-1:1
    for j=-1:1
        hold on
        for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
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
%savefig('3dmesh_z.fig');


%% Plot a vertical plane
[~,approx] = c.evaluateVPlane(axis="Y", lim=[-1.5, 1.5], dh=0.03, slice=0);
approx = approx(:,:,2); % Axis=Y 
xts = linspace(-1.5, 1.5, 120);
figure
imagesc([-1.5, 1.5], [c.bottom(), c.top()], real(approx)');
hold on
for s=1:c.nsurf; plot(xts, c.surfaces{s}.intf.fz(xts, zeros(size(xts))), 'k', 'LineWidth', 2); end
axis equal; axis tight; axis xy;
xlabel('x'); ylabel('z');
title('$E_y$', 'interpreter', 'latex', 'FontSize', 16)
colormap jet;
colorbar;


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


%% Calculate the divergence at a point
fprintf('\nCalculating Divergence\n----------------\n')
point = [-0.25, 0, 0.25];
div   = c.divergenceAt(point);
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', point(1), point(2), point(3));
fprintf('Divergence: (%e)+1i*(%e)\n', real(div), imag(div));


%% Plot just the Fresnel Error
figure;
[mesh,   field] = c.evaluateVPlane(axis="Y", lim=[-1.5, 1.5], dh=0.03, slice=0);
[mesh2, field2] = c.evaluateFresnelPlane(axis="Y", lim=[-1.5, 1.5], dh=0.03, slice=0);
data = real(field2(:,:,2) - field(:,:,2));
data = data'; % Reorientation for plotting
title("Solution Error in Two Dimensions (y=0)");
subtitle(sprintf("Absolute Mean Error: %d", mean(data, "all")));
hold on
imagesc([-1.5, 1.5], [c.bottom(), c.top()], data); 
yline(0); xlabel('x'); ylabel('z'); 
axis('tight'); axis('equal'); axis('xy');
colorbar('southoutside');


%% Calculate the optimal step size for divergence 
point = [-0.25, 0, 0.25];
D     = @(dh) c.divergenceAt(point, dh=dh);
obj   = @(dh) abs(D(dh) - D(dh/2));
dh_opt= fminbnd(obj, 1e-6, 1e-1);
fprintf('Optimal dh ≈ %.3e\n', dh_opt);
divval= D(dh_opt);
fprintf('Divergence: (%e)+1i*(%e)\n', real(divval), imag(divval));