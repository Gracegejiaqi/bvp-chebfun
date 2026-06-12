%% Example 4: Coupled nonlinear system of BVPs
%
% A well-posed second-order coupled system on [0, 1]:
%
%   u1'' = u1 .* u2 + sin(pi x),    u1(0) = 0,  u1(1) = 1,
%   u2'' = -u2 + u1.^2,             u2(0) = 1,  u2(1) = 0.
%
% Two second-order equations give a fourth-order system, matched by the
% four Dirichlet conditions, so the problem is square and well-posed.
% Chebfun's damped-Newton solver converges from the zero initial guess.

dom = [0, 1];
x = chebfun('x', dom);

N = chebop(dom);
N.op = @(x, u) [ diff(u{1}, 2) - u{1}.*u{2} - sin(pi*x);
                 diff(u{2}, 2) + u{2} - u{1}.^2 ];

N.lbc = @(u) [ u{1};        u{2} - 1 ];   % u1(0)=0, u2(0)=1
N.rbc = @(u) [ u{1} - 1;    u{2} ];        % u1(1)=1, u2(1)=0

N.init = [ 0*x; 0*x ];
u = N \ [0; 0];

u1 = u{1};  u2 = u{2};

% Residual check: substitute the solution back into both equations.
res1 = norm(diff(u1, 2) - u1.*u2 - sin(pi*x), inf);
res2 = norm(diff(u2, 2) + u2 - u1.^2, inf);
fprintf('\nCoupled BVP system solved with %d + %d degrees of freedom.\n', ...
        length(u1), length(u2))
fprintf('Residual (eq. 1): %.3e\nResidual (eq. 2): %.3e\n', res1, res2)

figure
plot(u, 'LineWidth', 1.8)
legend('u_1(x)', 'u_2(x)', 'Location', 'best')
xlabel('x'), ylabel('solution')
title('Solution of the coupled nonlinear BVP system')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex04_bvp_system.png'), 'Resolution', 150)
