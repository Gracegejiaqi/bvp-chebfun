%% Example 5: Comparison with an exact solution
%
%   y'' + 4y = 0,   y(0) = -2,   y(pi/4) = 10.
%
% The general solution is y = c1 cos(2x) + c2 sin(2x); the boundary
% conditions give c1 = -2, c2 = 10, so
%
%   y_exact(x) = -2 cos(2x) + 10 sin(2x).

dom = [0, pi/4];
N = chebop(dom);
N.op  = @(y) diff(y, 2) + 4*y;
N.lbc = -2;
N.rbc = 10;
y_num = N \ 0;

y_exact = @(x) -2*cos(2*x) + 10*sin(2*x);
xx = linspace(0, pi/4, 200);

figure
plot(y_num, 'b-', 'LineWidth', 2)
hold on
plot(xx, y_exact(xx), 'r--', 'LineWidth', 2)
legend('Chebfun numerical sol', 'analytical sol', 'Location', 'southeast')
xlabel('x'), ylabel('y(x)')
title('Chebfun vs analytical sol: y'''' + 4y = 0,  y(0)=-2,  y(\pi/4)=10')
grid on

max_err = norm(y_num(xx) - y_exact(xx), inf);
fprintf('Max pointwise error |y_num - y_exact| = %.3e\n', max_err)

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex05_exact_vs_numerical.png'), 'Resolution', 150)
