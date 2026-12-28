% plot_contour.m
%   Create contour plot of flux error vs MFS offset and number of source points

% plot_contour.m
%   Create contour plot of flux error vs MFS offset and number of source points

clearvars;
close all;

% Load the data
parent = fileparts(which(mfilename));
load(fullfile(parent, "data.mat"), "t");

% Extract unique values for each axis
nsrcpts_vals = unique(t.srcpts);
offset_vals = unique(t.dists);

% Get dimensions
n_srcs = length(nsrcpts_vals);
n_offs = length(offset_vals);

% Reshape ferror data into a 2D grid
% Data is collected with nsrcpts as outer loop, offset as inner loop
ferror_grid = reshape(t.ferror, n_offs, n_srcs);

% Apply logarithmic scale to the error data
log_ferror_grid = log10(ferror_grid);

% Create meshgrid for plotting
[X, Y] = meshgrid(nsrcpts_vals, offset_vals);

% Create a finer meshgrid for smoother interpolation
[X_fine, Y_fine] = meshgrid(linspace(min(nsrcpts_vals), max(nsrcpts_vals),100), ...
                            linspace(min(offset_vals), max(offset_vals), 100));

% Interpolate the log error data onto the finer grid
log_ferror_fine = interp2(X, Y, log_ferror_grid, X_fine, Y_fine, 'cubic');

% Create contour plot with interpolated data
fig = figure('Position', [100, 100, 800, 600]);
contourf(X_fine, Y_fine, log_ferror_fine, 20, 'EdgeColor', 'none');
colormap('turbo');
colorbar;
ax=gca;
xlabel('$\mathcal{N}$ Source Points', 'interpreter', 'latex');
ylabel('Source Point Offset', 'interpreter', 'latex');
ax.XTickLabel = compose('$%d^{2}$', [10,20,30,40,50,60]);
set(ax, 'FontSize', 20, 'FontWeight', 'bold', 'TickLabelInterpreter', 'latex');
title('$\log_{10}$ Relative Flux Error', 'interpreter', 'latex', 'FontSize', 24);
subtitle(sprintf("Minimum Error " + num2str(min(ferror_grid(:)))), 'interpreter', 'latex')
grid on; axis square;

% Save the figure
savefig(fullfile(parent, 'ferror_contour.fig'));