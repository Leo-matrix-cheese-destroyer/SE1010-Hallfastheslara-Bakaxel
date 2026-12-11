run krafter_lastfall_a.m

My = @(x) x.*N_B/2 - (x>=b1).*(x-b1).*R_z1 - (x>=L-b1).*(x-(L-b1)).*R_z2;
Mz = @(x) x.*F_D/2 - (x>=b1).*(x-b1).*R_y1 - (x>=L-b1).*(x-(L-b1)).*R_y2;

Tz = @(x) N_B/2 - (x>=b1).*R_z1 - (x>=L-b1).*R_z2;
Ty = @(x) F_D/2 - (x>=b1).*R_y1 - (x>=L-b1).*R_y2;

Mv = @(x) (x<L/2).*-F_D*dh/4 + (x>L/2).*F_D*dh/4;



x = linspace(0,L,1000);

% Figur: snittstorheter för lastfall a, tre diagram under varandra
fig_a = figure('Name', 'Lastfall a - snittstorheter', 'Units', 'centimeters', 'Position', [2 2 16 20]);
set(fig_a, 'DefaultLineLineWidth', 1.5, 'DefaultAxesFontSize', 10);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on; grid on;
plot(x, Ty(x), 'b'); plot(x, Tz(x), 'r');
title('Tvärkrafter'); xlabel('x [m]'); ylabel('Tvärkraft [N]');
legend('V_{y}', 'V_{z}', 'Location', 'eastoutside');

nexttile; hold on; grid on;
plot(x, My(x), 'b'); plot(x, Mz(x), 'r');
title('Böjmoment'); xlabel('x [m]'); ylabel('Böjmoment [Nm]');
legend('M_{y}', 'M_{z}', 'Location', 'eastoutside');

nexttile; grid on; hold on;
plot(x, Mv(x), 'b');
title('Vridmoment'); xlabel('x [m]'); ylabel('T_x [Nm]');

if spara_figurer
    exportgraphics(fig_a, 'figur4_B1_snittstorheter.pdf', 'ContentType', 'vector');
end
