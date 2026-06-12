%% Example 7: Lorenz attractor with Chebfun
%
% The Lorenz system is a classical example of deterministic chaos. We use
% chebop to solve the Lorenz equations for three nearly identical initial
% conditions, demonstrating sensitive dependence on initial data.

sigma = 10; rho = 28; beta = 8/3;
dom = [0 30];

x0 = 0; y0 = 1.0; z0 = 0;
eps1 =  1e-6;
eps2 = -1e-6;

ICs = [x0, y0,      z0;
       x0, y0+eps1, z0;
       x0, y0+eps2, z0];

N = chebop(dom);
N.op = @(t, x, y, z) [ diff(x) - sigma*(y - x);
                       diff(y) - (rho*x - y - x.*z);
                       diff(z) - (x.*y - beta*z) ];

sol = cell(3, 1);
for k = 1:3
    a = ICs(k,1); b = ICs(k,2); c = ICs(k,3);
    N.lbc = @(x, y, z) [x - a; y - b; z - c];
    U = N \ 0;
    sol{k} = U;
end

t = linspace(dom(1), dom(2), 4000).';
[xA, yA, zA] = deal(sol{1}{1}(t), sol{1}{2}(t), sol{1}{3}(t));
[xB, yB, zB] = deal(sol{2}{1}(t), sol{2}{2}(t), sol{2}{3}(t));
[xC, yC, zC] = deal(sol{3}{1}(t), sol{3}{2}(t), sol{3}{3}(t));

% Pairwise separation of trajectories
dAB = sqrt((xA-xB).^2 + (yA-yB).^2 + (zA-zB).^2);
dAC = sqrt((xA-xC).^2 + (yA-yC).^2 + (zA-zC).^2);
dBC = sqrt((xB-xC).^2 + (yB-yC).^2 + (zB-zC).^2);

figure('Position', [100 100 900 400])

subplot(1, 2, 1)
plot3(xA, yA, zA, 'LineWidth', 0.5), hold on
plot3(xB, yB, zB, 'LineWidth', 0.5)
plot3(xC, yC, zC, 'LineWidth', 0.5)
view(20, 15), grid on
title('Lorenz attractor — three trajectories')
legend('IC A', 'IC B', 'IC C', 'Location', 'northeast')

subplot(1, 2, 2)
semilogy(t, dAB, t, dAC, t, dBC, 'LineWidth', 1)
xlabel('t'), ylabel('||\Delta(t)||_2 (log scale)')
title('Separation of trajectories (sensitive dependence)')
legend('A vs B', 'A vs C', 'B vs C', 'Location', 'southeast')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex07_lorenz.png'), 'Resolution', 150)
