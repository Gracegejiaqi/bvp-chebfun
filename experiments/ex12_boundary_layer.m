%% Experiment 12: Singularly perturbed BVP — boundary layers and adaptivity
%
% Convection–diffusion problem
%
%   eps u'' + u' = 1,   u(0) = u(1) = 0,
%
% whose solution develops a boundary layer of width O(eps) at x = 0.
% Exact solution:
%
%   u(x) = x - (1 - e^{-x/eps}) / (1 - e^{-1/eps}).
%
% As eps decreases, Chebfun automatically increases the polynomial degree
% to resolve the layer; we record the adaptive length and the error
% against the exact solution.

epsilons = [1e-1, 1e-2, 1e-3, 1e-4];
dofs = zeros(size(epsilons));
errs = zeros(size(epsilons));

figure, hold on
styles = {'-', '--', '-.', ':'};

for j = 1:numel(epsilons)
    ep = epsilons(j);

    N = chebop(0, 1);
    N.op  = @(u) ep*diff(u, 2) + diff(u);
    N.lbc = 0;
    N.rbc = 0;
    u = N \ 1;

    u_exact = @(x) x - (1 - exp(-x/ep)) / (1 - exp(-1/ep));
    xx = linspace(0, 1, 5000);
    dofs(j) = length(u);
    errs(j) = norm(u(xx) - u_exact(xx), inf);

    plot(u, styles{j}, 'LineWidth', 1.5)
end

legend(arrayfun(@(e) sprintf('\\epsilon = %.0e', e), epsilons, ...
       'UniformOutput', false), 'Location', 'south')
xlabel('x'), ylabel('u(x)')
title('Boundary layer at x = 0 as \epsilon \rightarrow 0')
grid on

fprintf('\n%12s %12s %14s\n', 'epsilon', 'Chebfun DOF', 'max error')
for j = 1:numel(epsilons)
    fprintf('%12.0e %12d %14.3e\n', epsilons(j), dofs(j), errs(j))
end

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex12_boundary_layer.png'), 'Resolution', 150)
