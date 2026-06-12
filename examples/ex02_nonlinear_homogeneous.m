%% Example 2: Nonlinear homogeneous BVP
%
%   y''(x) + y(x)^3 = 0,   y(0) = 0,   y(1) = 1.
%
% Also plots the Chebyshev coefficient decay of the computed solution,
% illustrating Chebfun's spectral accuracy.

dom = [0, 1];
N = chebop(dom);
N.op  = @(y) diff(y, 2) + y.^3;
N.lbc = 0;
N.rbc = 1;

y_num = N \ 0;

figure
plot(y_num, 'b-', 'LineWidth', 2)
xlabel('x'), ylabel('y(x)')
title('Chebfun: y'''' + y^3 = 0,  y(0)=0,  y(1)=1')
legend('Numerical solution', 'Location', 'southeast')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex02_solution.png'), 'Resolution', 150)

figure
plotcoeffs(y_num)
title('Chebfun coefficient decay')
exportgraphics(gcf, fullfile(figdir, 'ex02_coeff_decay.png'), 'Resolution', 150)
