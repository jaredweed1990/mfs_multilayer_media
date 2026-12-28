% make_plots.m

format long
close all;
clearvars;
warning('off','MATLAB:rankDeficientMatrix');
parent = fileparts(which(mfilename));

fig=figure;
tab = tiledlayout(1,2,'TileSpacing','tight','Padding','tight');

% Second plot
load("data_flat.mat");
ax = nexttile();
plot(ax, s.omega, s.ftrans, '-r', s.omega, s.frefl, '-b', 'LineWidth', 3);
ylabel("Reflectance & Transmittance Ratio");
axis tight; grid on;
xlabel("$\omega$", 'Interpreter', 'latex');
title('Flat Interfaces');
set(gca, 'FontSize', 20);

% First plot
load("data.mat");
ax = nexttile();
plot(ax, t.omega, t.ftrans, '-r', t.omega, t.frefl, '-b', 'LineWidth', 3);
axis tight; grid on; 
xlabel("$\omega$", 'Interpreter', 'latex');
title('Biperiodic Interfaces');
set(gca, 'FontSize', 20);

lg = legend(ax, {'Transmission', 'Reflection'}, 'orientation','horizontal');
lg.Layout.Tile = 'south';
title(tab, "Reflectance & Transmittance by Frequency", 'FontSize', 30);
%subtitle(sprintf("Maximum Flux Error: " + max(t.ferror)));
%exportgraphics(fig, fullfile(parent, "corrugated_spectra.png"));
