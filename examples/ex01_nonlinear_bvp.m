%% Example 1: Nonlinear BVP with non-standard boundary conditions
%
%   u''(x) + u'(x) e^{u(x)} = mu sin(2 pi x),   x in [0, 1],
%   u(0) = 1,
%   u'(1) + u(1)^3 = 0,
%
% with mu = 12. The right boundary condition is nonlinear in u.

mu  = 12;
dom = [0, 1];
x   = chebfun('x', dom);

N = chebop(dom);
N.op  = @(x, u) diff(u, 2) + diff(u).*exp(u);
N.lbc = 1;                            % u(0) = 1
N.rbc = @(u) diff(u) + u.^3;          % u'(1) + u(1)^3 = 0

rhs = mu * sin(2*pi*x);
u   = N \ rhs;

figure
plot(u, 'LineWidth', 2)
xlabel('x'), ylabel('u(x)')
title('Solution u(x) of nonlinear BVP')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex01_nonlinear_bvp.png'), 'Resolution', 150)
