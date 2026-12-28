% Make Run Plots
format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));


%% Build cell components
fprintf('\nSkeletonization Scheme\n----------------------\n')
c = Maxwell({Medium(eps=1), ...
             Interface(func=Sinxcosy(0.1,1,1,0,0), zpos=0), ...
             Medium(eps=4)});
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=4);
c.buildSources(npts=30, offset=0.15)
c.buildSurfaces(sratio=1.1);
c.buildBoxes(npts=30, offset=0, cheby=false);
c.buildProxies(npts=30, radius=1.5, fib=true);
c.buildRadSurfs(npts=20, cheby=false);
c.draw();


%% Calculate component matrices
fprintf('\nComponent Matrices\n------------------\n')
c.computeMatrices(bragg=10);
c.solve();


%% Generate volume data to plot slices in for Ey
fprintf('\nVolume Solution\n----------------\n')
[mesh, inc, scat] = c.evaluateVolume(dh=0.03);
save(fullfile(parent,"scat.mat"), "scat");
save(fullfile(parent,"inc.mat"), "inc");
save(fullfile(parent,"mesh.mat"), "mesh");


%% Plot the cell
total = inc+scat;
idx = 1; % 1=x, 2=y, 3=z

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
        hold on;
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
%limit = max(abs(real(total(:))));
%clim([-limit, limit])
colorbar;
savefig(sprintf("3dmesh_"+idx+".fig"));