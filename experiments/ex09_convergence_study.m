%% Experiment 9: Convergence of finite differences vs Chebfun
%
% Test problem with known exact solution (same as Example 5):
%
%   y'' + 4y = 0,   y(0) = -2,   y(pi/4) = 10,
%   y_exact(x) = -2 cos(2x) + 10 sin(2x).
%
% A standard second-order centered finite-difference scheme converges as
% O(h^2), so each grid refinement by 2 reduces the error by about 4.
% Chebfun's spectral collocation reaches machine precision with a small
% adaptively chosen number of degrees of freedom.

a = 0; b = pi/4;
y_exact = @(x) -2*cos(2*x) + 10*sin(2*x);

% ---- Second-order finite differences on successively finer grids ----
Ns = [8 16 32 64 128 256 512 1024];
fd_err = zeros(size(Ns));

for j = 1:numel(Ns)
    n = Ns(j);                       % number of interior points
    h = (b - a) / (n + 1);
    xi = a + (1:n)'*h;

    % Discretize y'' + 4y = 0:  (y_{i-1} - 2y_i + y_{i+1})/h^2 + 4 y_i = 0
    main = (-2/h^2 + 4) * ones(n, 1);
    off  = (1/h^2) * ones(n-1, 1);
    A = diag(main) + diag(off, 1) + diag(off, -1);

    rhs = zeros(n, 1);
    rhs(1)   = rhs(1)   - y_exact(a)/h^2;
    rhs(end) = rhs(end) - y_exact(b)/h^2;

    yi = A \ rhs;
    fd_err(j) = norm(yi - y_exact(xi), inf);
end

% ---- Chebfun solution ----
N = chebop([a, b]);
N.op  = @(y) diff(y, 2) + 4*y;
N.lbc = -2;
N.rbc = 10;
y_cheb = N \ 0;

xx = linspace(a, b, 2000);
cheb_err = norm(y_cheb(xx) - y_exact(xx), inf);
cheb_dof = length(y_cheb);

% ---- Report ----
fprintf('\n%8s %14s %12s\n', 'N (FD)', 'max error', 'order')
fprintf('%8d %14.3e %12s\n', Ns(1), fd_err(1), '-')
for j = 2:numel(Ns)
    order = log2(fd_err(j-1) / fd_err(j));
    fprintf('%8d %14.3e %12.2f\n', Ns(j), fd_err(j), order)
end
fprintf('\nChebfun: %d degrees of freedom, max error %.3e\n', cheb_dof, cheb_err)

figure
loglog(Ns, fd_err, 'o-', 'LineWidth', 1.5), hold on
loglog(Ns, fd_err(1) * (Ns(1)./Ns).^2, 'k--', 'LineWidth', 1)
yline(cheb_err, 'r-', 'LineWidth', 1.5);
xlabel('Number of grid points N')
ylabel('Max pointwise error')
legend('Finite differences', 'O(N^{-2}) reference', ...
       sprintf('Chebfun (%d DOF)', cheb_dof), 'Location', 'southwest')
title('FD convergence vs Chebfun spectral accuracy')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex09_convergence.png'), 'Resolution', 150)
