%% Example 3: Nonlinear inhomogeneous BVP
%
%   v''(x) = 3 v + x^2 + 10 v^3,   x in [0, 1],
%   v(0) = v(1) = 0.

N = chebop(0, 1);
x = chebfun('x', [0, 1]);
N.op  = @(x, v) diff(v, 2) - 3*v - 10*v.^3 - x.^2;
N.lbc = 0;
N.rbc = 0;

v = N \ 0;

figure
plot(v, 'LineWidth', 2)
xlabel('x'), ylabel('v(x)')
title('Solution to the nonlinear BVP')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex03_nonlinear_inhomogeneous.png'), 'Resolution', 150)
