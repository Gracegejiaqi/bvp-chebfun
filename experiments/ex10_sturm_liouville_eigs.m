%% Experiment 10: Sturm–Liouville eigenvalues with chebop
%
% Regular Sturm–Liouville problem
%
%   -y'' = lambda y,   y(0) = y(pi) = 0,
%
% with known eigenvalues lambda_n = n^2 and eigenfunctions sin(n x).
% We compute the first 6 eigenpairs with Chebfun's eigs and compare with
% the analytic values.

dom = [0, pi];
N = chebop(dom);
N.op  = @(y) -diff(y, 2);
N.lbc = 0;
N.rbc = 0;

k = 6;
[V, D] = eigs(N, k, 'sr');           % smallest-real eigenvalues
lam = sort(diag(D));
lam_exact = (1:k)'.^2;

fprintf('\n%4s %16s %16s %14s\n', 'n', 'computed', 'exact (n^2)', 'abs error')
for n = 1:k
    fprintf('%4d %16.10f %16.0f %14.3e\n', ...
        n, lam(n), lam_exact(n), abs(lam(n) - lam_exact(n)))
end

figure
plot(V, 'LineWidth', 1.2)
xlabel('x'), ylabel('y_n(x)')
title('First 6 eigenfunctions of -y'''' = \lambda y,  y(0)=y(\pi)=0')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex10_sl_eigenfunctions.png'), 'Resolution', 150)
