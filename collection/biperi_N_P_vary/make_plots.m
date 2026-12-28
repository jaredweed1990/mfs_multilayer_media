% Make_plots.m
format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));
load('data.mat');

X = t.nsrcpts; x = unique(X);
Y = t.nprxpts; y = unique(Y);
Zu = cell2mat(cellfun(@(z) z, t.uapprox, 'UniformOutput', false));
Zd = cell2mat(cellfun(@(z) z, t.dapprox, 'UniformOutput', false));
Du = t.udiv;
Dd = t.ddiv;
Dr = t.reldiv;
F  = t.ferror;
for i=1:height(t)
    for j=1:3
        xi = find(x==X(i));
        yi = find(y==Y(i));
        zu(yi,xi,j)=Zu(i,j);
        zd(yi,xi,j)=Zd(i,j);
        du(yi,xi)=Du(i);
        dd(yi,xi)=Dd(i);
        dr(yi,xi)=Dr(i);
        ff(yi,xi)=F(i);
    end
end

%% Create udiff features from the data
zu_fixn = vecnorm(squeeze(diff(zu(:,end,:))),2,2);
zu_fixp = vecnorm(squeeze(diff(zu(end,:,:))),2,2);
zd_fixn = vecnorm(squeeze(diff(zd(:,end,:))),2,2);
zd_fixp = vecnorm(squeeze(diff(zd(end,:,:))),2,2);

%% Total Combined Plot
close all;

% Create tiled layout: 3 rows × 3 columns, column-major filling
figure
t = tiledlayout(3,3,'TileSpacing','tight','Padding','tight','TileIndexing','column');

% x-mesh
% Load the cell figure 
ax3D = nexttile();
f3d = openfig('3dmesh_1.fig','invisible');  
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
set(ax3D, 'FontSize', 20, 'FontWeight', 'bold');
view([61,14]);
title(ax3D, "$\Re(E_x)$",'Interpreter','latex','FontSize', 24);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);

% y-mesh
% Load the cell figure 
ax3D = nexttile();
f3d = openfig('3dmesh_2.fig','invisible');  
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
view([61,14]);
set(ax3D, 'FontSize', 20, 'FontWeight', 'bold');
title(ax3D, "$\Re(E_y)$",'Interpreter','latex','FontSize', 24);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);

% z-mesh
% Load the cell figure 
ax3D = nexttile();
f3d = openfig('3dmesh_3.fig','invisible');  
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
view([61,14]);
set(ax3D, 'FontSize', 20, 'FontWeight', 'bold');
title(ax3D, "$\Re(E_z)$",'Interpreter','latex','FontSize', 24);
axis(ax3D, 'equal');
axis(ax3D, 'tight');
close(f3d);

% Fixed P plots
% Pointwise
ax = nexttile();
semilogy(x(2:end), zu_fixp, '-+','LineWidth',2,'DisplayName','z=0.25');
hold on;
semilogy(x(2:end), zd_fixp, '-.o','LineWidth',2,'DisplayName','z=-0.25');
ylabel('Pointwise Error'); 
grid on; axis tight; ylim padded; 
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% First plot only
title('Convergence for $\mathcal{P}=60^2$','Interpreter','latex','FontSize',24);
legend

% Flux Error
ax = nexttile();
semilogy(x, ff(end,:),'-*','LineWidth',2); 
ylabel('Flux Error');
grid on; axis tight; ylim padded; 
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Divergence
ax = nexttile();
semilogy(x, dr(end,:),'-*','LineWidth',2);
ylabel('Divergence'); 
grid on; axis tight; ylim padded; 
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
xlabel(ax,'Source Points $\mathcal{N}$','Interpreter','latex')
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Fixed N plots
ax = nexttile();
semilogy(x(2:end), zu_fixn, '-+','LineWidth',2,'DisplayName','z=0.25');
hold on;
semilogy(x(2:end), zd_fixn, '-.o','LineWidth',2,'DisplayName','z=-0.25');
grid on; axis tight; ylim padded; 
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% First plot only
title('Convergence for $\mathcal{N}=60^2$','Interpreter','latex','FontSize',24);
legend

% Flux Error
ax = nexttile();
semilogy(x, ff(:,end),'-*','LineWidth',2); 
grid on; axis tight; ylim padded;
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Divergence
ax = nexttile();
semilogy(x, dr(:,end),'-*','LineWidth',2);
grid on; axis tight; ylim padded; 
xlim([10,60]); ylim([1e-13 1e-2])
xticks([10,20,30,40,50,60]);
xtickangle(0);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
xlabel(ax,'Proxy Points $\mathcal{P}$','Interpreter','latex')
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');


%% Save figure
savefig('combined_3d_tiled.fig');
exportgraphics(t,'combined_3d_tiled.png','Resolution',300);