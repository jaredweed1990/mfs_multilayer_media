% make_cell

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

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

c = Maxwell(setup);
c.setWaveform(theta=pi/4, phi=9*pi/10, omega=4);
c.buildBoxes(npts=20, offset=0, cheby=false);
c.buildRadSurfs(npts=20, cheby=false);
c.buildSources(npts=30, offset=0.15)
c.buildSurfaces(sratio=1.1);
c.buildProxies(npts=20, radius=1.5, fib=true);
%c.draw();

%%
idx = 1;
field = inc + scat;
fig = figure;

% Create mesh surfaces and volume slices
surf=cell(c.nsurf,1); for s=1:c.nsurf; surf{s}=Surface(c.surfaces{s}.intf,npts=40); end
xs=-1.5; ys=[0, 1.5]; zs=[-25.5, c.bottom()];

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
zlim([-25.5, -20.5])
colormap jet;
colorbar;
set(gca, 'FontSize', 20, 'FontWeight', 'bold');
title("$\Re(E_x)$", 'interpreter', 'latex', 'fontsize', 30);
savefig(sprintf('3dmesh' + string(idx) + '.fig'));