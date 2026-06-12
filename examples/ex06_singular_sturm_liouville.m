%% Example 6: Singular Sturm–Liouville problem
%
%   -(x y')' = mu x y + f(x),    0 <= x <= 1,
%   y, y' bounded as x -> 0,
%   y(1) = 0,
%
% with f given and mu not an eigenvalue of the homogeneous problem.
% Here f(x) = sin(pi x) and mu = 10.

dom = [0, 1];

mu = 10;                              % not an eigenvalue
f = chebfun(@(x) sin(pi*x), dom);

N = chebop(dom);
N.op  = @(x, y) -diff(y) - x.*diff(y, 2) - mu*x.*y;
N.rbc = 0;
N.lbc = @(y) diff(y) - 1;             % regularity condition at x = 0

y = N \ f;

figure
plot(y, 'LineWidth', 2)
title('Solution to BVP')
xlabel('x'), ylabel('y(x)')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex06_singular_sl.png'), 'Resolution', 150)
