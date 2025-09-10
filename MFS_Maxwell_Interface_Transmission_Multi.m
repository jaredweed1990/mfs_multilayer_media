% 3D_MFS_Maxwell_Interface_Transmission_Multi.m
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
% Last Modified: 08/16/2025
% Author: Jared M. Weed

% Define the media and interfaces for the problem
% Note: Use a Flat Interface object to position the radiation 
% ceiling and floor of the MFS cell.

% Assumptions:
% The cell is of unit width centered on 0 [-0.5, 0.5];
% The grating of the volumetric solution is set to be 20ppu.
% The maximum Bragg order for Rayleigh scattering is 10th order.


%% Define the MFS cell and Waveform
fprintf('\nProblem Definition\n------------------\n')
c = MFScell({Interface(zpos=1), ...
             Medium(eps=1), ...    
             Interface(func=Sinxcosy(0.1, 1, 1, 1, 1), zpos=0), ...
             Medium(eps=1), ...
             Interface(zpos=-1)}, ...
             width=2, ...
             dirichlet=false);
%Interface(func=Sinxcosy(0.1, 1, 1, 1, 1), zpos=0), ...

% Build the cell components
fprintf('\nSkeletonization Scheme\n----------------------\n')
c.setWaveform(theta=4*pi/3, phi=4*pi/6, omega=2);
c.buildSurfaces(npts=18);
c.buildSources(npts=15, offset=0.07, outward=true)
c.buildBoxes(npts=15, offset=0, cheby=false);
c.buildProxies(npts=15, radius=1.5, fib=true);
c.buildRadSurfs(npts=15, cheby=false);

% Draw the resulting MFS cell
%c.draw(boxes=false, proxies=false, radsurfs=false, wavevectors=false);
c.draw(normals=true)


%% Calculate the component matrices
fprintf('\nComponent Matrices\n------------------\n')
c.computeAmatrix();
c.computeBmatrix();
c.computeCmatrix();
c.computeQmatrix();
c.computeZmatrix();
c.computeVmatrix();
c.computeWmatrix(bragg=10);


%% Solve for MFS coefficients
fprintf('\nCoefficients\n------------\n')
c.solve();


%% Compute volumetric data
fprintf('\nVolume Solution\n----------------\n')
tic; fprintf("Calculating volumetric data ... ");
hvol=0.05;

% Create the 3-space target points, creating one additional layer
% of points for the finite difference calculations in the
% divergence
xticks=-0.5-hvol:hvol:0.5+hvol; yticks=xticks;
zticks=c.top()+hvol:-hvol:c.bottom()-hvol;
[xpts, ypts, zpts] = meshgrid(xticks,yticks,zticks);
targets = [xpts(:) ypts(:) zpts(:)];

% Calculate the solutions for all target points
[~, solns] = c.evaluateAt(targets);
incident   = exp(1i*targets*c.waveform.U')*c.waveform.E;
scatter3d  = reshape(solns, width(xticks), width(yticks), width(zticks), []);
incident3d = reshape(incident, width(xticks), width(yticks), width(zticks), []);
diverg3d   = divergence(xticks, yticks, zticks, ...
             scatter3d(:,:,:,1), scatter3d(:,:,:,2), scatter3d(:,:,:,3));

% Resize the field matrices to remove the shell points
diverg3d   = diverg3d(2:end-1,2:end-1,2:end-1);
incident3d = incident3d(2:end-1,2:end-1,2:end-1,:);
scatter3d  = scatter3d(2:end-1,2:end-1,2:end-1,:);
xpts=xpts(2:end-1,2:end-1,2:end-1);
ypts=ypts(2:end-1,2:end-1,2:end-1);
zpts=zpts(2:end-1,2:end-1,2:end-1);
xticks=xticks(2:end-1); yticks=yticks(2:end-1); zticks=zticks(2:end-1);

fprintf("done in " + toc + "s\n");
clear incident solns


%% Calculate flux errors
Ei_flux = c.getIncidentPower();
[Ep_flux, En_flux] = c.getScatteredPower();
fprintf('\nFlux Data\n---------\n');
fprintf('Incident power      = %.12f W/m^2\n', abs(Ei_flux));
fprintf('Scattered power     = %.12f W/m^2\n', abs(Ep_flux + En_flux));
fprintf('Relative flux error = %e W/m^2\n', abs(Ep_flux + En_flux - Ei_flux)/abs(Ei_flux));
fprintf('Wave reflected      = %.12f%%\n', 100*abs(Ep_flux)/abs(Ei_flux));
fprintf('Wave transmitted    = %.12f%%\n', 100*abs(En_flux)/abs(Ei_flux));


%% Evaluate a test point when assuming a singular flat interface
%points   = [-0.25, 0, -0.25];
points   = [-0.25, 0, 0.55];
[~,solns]= c.evaluateAt(points);
incident = exp(1i*points*c.waveform.U')*c.waveform.E;
%div      = interp3(xticks, yticks, zticks, diverg3d, ...
%           points(1), points(2), points(3), 'linear');

% Print incident error (useful only in the case of constant mu & eps)
fprintf('\nTest Solution(s)\n-----------------\n')
fprintf('Point x=%.2f y=%.2f z=%.2f...\n', points(1), points(2), points(3));
fprintf('x appro: (%e)+1i*(%e)\n', real(solns(1)), imag(solns(1)));
fprintf('y appro: (%e)+1i*(%e)\n', real(solns(2)), imag(solns(2)));
fprintf('z appro: (%e)+1i*(%e)\n', real(solns(3)), imag(solns(3)));
fprintf('Real error: %e\n', norm(real(solns-incident)));

% Print divergence
%fprintf('Divergence: (%e)+1i*(%e)\n', real(div), imag(div));


%% Draw the incident and scattered fields for each dimension
figure
chart = tiledlayout(2,3,'Tilespacing','compact'); tile=zeros(1,6);
title(chart, "Volumetric Electric Field for $\theta$=" + c.waveform.theta + ...
             " and $\phi$=" + c.waveform.phi, 'interpreter', 'latex', 'fontsize', 16);
subtitle(chart, "PPU - Surface: " + c.nsrfpts + " Box: " + c.nboxpts + ...
                " Radsurf: " + c.nradpts + " Source: " + c.nprxpts + " Proxy: " + c.nprxpts + "");

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf,npts=40); end
xs=[-1.5, 0]; ys=xs; zs=[c.bottom(), c.centers];

% Incident Components
clim=0;
components = ["Ex incidence", "Ey incidence", "Ez incidence"];
for t=1:3
    tile(t) = nexttile(chart); title(components(t));
    hold on

    % Build each cell and neighboorhood
    E = incident3d(:,:,:,t);
    for i=-1:1
        for j=-1:1
            for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
            phase = (c.waveform.phase(1)^i)*(c.waveform.phase(2)^j);
            h = slice(xpts+i, ypts+j, zpts, real(phase*E), xs, ys, zs);
            for k=1:size(h,1); h(k).FaceColor='interp'; h(k).EdgeColor='none'; end      
        end
    end
    xlabel('x'); ylabel('y'); zlabel('z'); view([135,30])
    axis tight; axis square;
    clim = max(max(abs(E(:))), clim);
    clear E
end

% Scattered Components
components = ["Scattered Ex", "Scattered Ey", "Scattered Ez"];
for t=1:3
    tile(t+3) = nexttile(chart); title(components(t));
    hold on

    % Build each cell and neighboorhood
    E = scatter3d(:,:,:,t);
    for i=-1:1
        for j=-1:1
            for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
            phase = (c.waveform.phase(1)^i)*(c.waveform.phase(2)^j);
            h = slice(xpts+i, ypts+j, zpts, real(phase*E), xs, ys, zs);
            for k=1:size(h,1); h(k).FaceColor='interp'; h(k).EdgeColor='none'; end      
        end
    end
    xlabel('x'); ylabel('y'); zlabel('z'); view([135,30])
    axis tight; axis square;
    clim = max(max(abs(E(:))), clim);
    clear E
end

% Affix the colorbar
set(tile, 'Colormap', jet, 'CLim', [-clim clim]);
cbh=colorbar(tile(end)); cbh.Layout.Tile='east';
clear h


%% Draw the divergence field for each dimension
figure
chart = tiledlayout(1,1,'Tilespacing','compact'); tile=zeros(1,1);
title(chart, "Divergence Field for $\theta$=" + c.waveform.theta + ...
             " and $\phi$=" + c.waveform.phi, 'interpreter', 'latex', 'fontsize', 16);
subtitle(chart, "PPU - Surface: " + c.nsrfpts + " Box: " + c.nboxpts + ...
                " Radsurf: " + c.nradpts + " Source: " + c.nprxpts + " Proxy: " + c.nprxpts + "");

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf,npts=40); end
xs=[-1.5, 0]; ys=xs; zs=[c.bottom(), c.centers];

tile(1) = nexttile(chart); title("Scattering Field Divergence");

% Build each cell and neighboorhood
hold on
for i=-1:1
    for j=-1:1
        for s=1:c.nsurf; surf{s}.draw(shift=[i j 0], mesh=true); end
        h = slice(xpts+i, ypts+j, zpts, abs(diverg3d), xs, ys, zs);
        for k=1:size(h,1); h(k).FaceColor='interp'; h(k).EdgeColor='none'; end      
    end
end
xlabel('x'); ylabel('y'); zlabel('z'); view([135,30])
axis tight; axis square;
clim = max(max(abs(diverg3d(:))), 0);
 
% Affix the colorbar
set(tile, 'Colormap', jet, 'CLim', [0 clim]);
cbh=colorbar(tile(end)); cbh.Layout.Tile='east';
