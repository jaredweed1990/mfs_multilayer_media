% Make_plots.m
format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

%% Total Combined Plot
close all;

% Create tiled layout: 3 rows × 3 columns, column-major filling
figure
t = tiledlayout(3,3,'TileSpacing','compact','Padding','tight','TileIndexing','column');

% x-mesh
% Load the cell figure 
ax3D = nexttile(1,[3,1]);
f3d = openfig('3dmesh1.fig','invisible');  
axOld = findobj(f3d,'Type','axes');
copyobj(allchild(axOld), ax3D);
ax3D.XLabel.String = axOld.XLabel.String;
ax3D.YLabel.String = axOld.YLabel.String;
ax3D.ZLabel.String = axOld.ZLabel.String;
ax3D.XLim = axOld.XLim;
ax3D.YLim = axOld.YLim;
ax3D.ZLim = axOld.ZLim;
ax3D.XScale = axOld.XScale;
ax3D.YScale = axOld.YScale;
ax3D.ZScale = axOld.ZScale;
ax3D.View = axOld.View;
colormap(ax3D, jet); colorbar(ax3D);
set(ax3D, 'FontSize', 16, 'FontWeight', 'bold');
title(ax3D, axOld.Title.String,'Interpreter','latex','FontSize', 18);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);

% x-mesh
% Load the cell figure 
ax3D = nexttile(4,[3,1]);
f3d = openfig('3dmesh2.fig','invisible');  
axOld = findobj(f3d,'Type','axes');
copyobj(allchild(axOld), ax3D);
ax3D.XLabel.String = axOld.XLabel.String;
ax3D.YLabel.String = axOld.YLabel.String;
ax3D.ZLabel.String = axOld.ZLabel.String;
ax3D.XLim = axOld.XLim;
ax3D.YLim = axOld.YLim;
ax3D.ZLim = axOld.ZLim;
ax3D.XScale = axOld.XScale;
ax3D.YScale = axOld.YScale;
ax3D.ZScale = axOld.ZScale;
ax3D.View = axOld.View;
colormap(ax3D, jet); colorbar(ax3D);
set(ax3D, 'FontSize', 16, 'FontWeight', 'bold');
title(ax3D, axOld.Title.String,'Interpreter','latex','FontSize', 18);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);

% x-mesh
% Load the cell figure 
ax3D = nexttile(7,[3,1]);
f3d = openfig('3dmesh3.fig','invisible');  
axOld = findobj(f3d,'Type','axes');
copyobj(allchild(axOld), ax3D);
ax3D.XLabel.String = axOld.XLabel.String;
ax3D.YLabel.String = axOld.YLabel.String;
ax3D.ZLabel.String = axOld.ZLabel.String;
ax3D.XLim = axOld.XLim;
ax3D.YLim = axOld.YLim;
ax3D.ZLim = axOld.ZLim;
ax3D.XScale = axOld.XScale;
ax3D.YScale = axOld.YScale;
ax3D.ZScale = axOld.ZScale;
ax3D.View = axOld.View;
colormap(ax3D, jet); colorbar(ax3D);
set(ax3D, 'FontSize', 16, 'FontWeight', 'bold');
title(ax3D, axOld.Title.String,'Interpreter','latex','FontSize', 18);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);
%% Save figure
savefig('combined_3d_tiled.fig');
exportgraphics(t,'combined_3d_tiled.png','Resolution',300);