% Make_plots.m
format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));
load('data.mat');

X = t.nsrcpts; x = unique(X);
Y = t.nprxpts; y = unique(Y);
% Here, the error is already calculated as the difference between the
% solution approximation and the fresnel exact solution. Taking the 
% vecnorm gets the error magnitude
Zu = cell2mat(cellfun(@(z) z(2), t.uerror, 'UniformOutput', false));
Zd = cell2mat(cellfun(@(z) z(2), t.derror, 'UniformOutput', false));
Du = t.udiv;
Dd = t.ddiv;
Dr = t.reldiv;
F  = t.ferror;
for i=1:height(t)
    xi = find(x==X(i));
    yi = find(y==Y(i));
    zu(yi,xi)=Zu(i);
    zd(yi,xi)=Zd(i);
    du(yi,xi)=Du(i);
    dd(yi,xi)=Dd(i);
    dr(yi,xi)=Dr(i);
    ff(yi,xi)=F(i);
end

%% Total Combined Plot
close all;

% Create tiled layout: 3 rows × 5 columns, column-major filling
figure
t = tiledlayout(3,5,'TileSpacing','compact','Padding','tight','TileIndexing','column');

% Load the cell figure 
ax3D = nexttile(1,[3,3]);
f3d = openfig('3dmesh.fig','invisible');  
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
colormap(ax3D, jet);colorbar;
view([61,14]);
set(gca, 'FontSize', 20, 'FontWeight', 'bold');
title(ax3D, "$\Re(E_y)$",'Interpreter','latex','FontSize', 24);
axis equal; axis tight;
close(f3d);

% Fixed P plots
% Pointwise
ax = nexttile(10);
semilogy(x, zu(end,:), '-+','LineWidth',2,'DisplayName','z=0.25');
hold on;
semilogy(x, zd(end,:), '-.o','LineWidth',2,'DisplayName','z=-0.25');
ylabel('Pointwise Error'); 
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% First plot only
title('Convergence for $\mathcal{P}=30^2$','Interpreter','latex','FontSize',24);
legend

% Flux Error
ax = nexttile();
semilogy(x, ff(end,:),'-*','LineWidth',2);
ylabel('Flux Error'); 
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Divergence
ax = nexttile();
semilogy(x, dr(end,:),'-*','LineWidth',2);
ylabel('Divergence'); 
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
xlabel(ax,'Source Points $\mathcal{N}$','Interpreter','latex')
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Fixed N plots
ax = nexttile();
semilogy(x, zu(:,end), '-+','LineWidth',2,'DisplayName','z=0.25');
hold on;
semilogy(x, zd(:,end), '-.o','LineWidth',2,'DisplayName','z=-0.25');
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% First plot only
title('Convergence for $\mathcal{N}=30^2$','Interpreter','latex','FontSize',24);
legend

% Flux Error
ax = nexttile();
semilogy(x, ff(:,end),'-*','LineWidth',2); 
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');

% Divergence
ax = nexttile();
semilogy(x, dr(:,end),'-*','LineWidth',2);
grid on; axis tight; ylim padded; 
xlim([10,30]); ylim([1e-13 1e-2])
xticks([10,15,20,25,30]);
yticks([1e-12,1e-8,1e-4]);
ax.XTickLabel = compose('$%d^{2}$', ax.XTick);
xlabel(ax,'Proxy Points $\mathcal{P}$','Interpreter','latex')
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');


%% Save figure
savefig('combined_3d_tiled.fig');
exportgraphics(t,'combined_3d_tiled.png','Resolution',300);