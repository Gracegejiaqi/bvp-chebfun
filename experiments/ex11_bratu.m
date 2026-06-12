%% Experiment 11: The Bratu problem — non-uniqueness of BVP solutions
%
%   u'' + lambda e^u = 0,   u(0) = u(1) = 0.
%
% For 0 < lambda < lambda_c (approximately 3.51), the problem has TWO
% solutions; they merge at the fold lambda = lambda_c and no solution
% exists beyond it. This illustrates case (ii) of the existence discussion:
% Newton's method converges to different solutions depending on the
% initial guess.

lambda = 1;
x = chebfun('x', [0, 1]);

N = chebop(0, 1);
N.op  = @(u) diff(u, 2) + lambda*exp(u);
N.lbc = 0;
N.rbc = 0;

% Lower branch: start from the zero function
N.init = 0*x;
u_low = N \ 0;

% Upper branch: start from a tall parabolic bump (max = 5) so the damped
% Newton iteration is attracted to the large-amplitude solution instead.
N.init = 20*x.*(1 - x);
u_up = N \ 0;

fprintf('\nBratu problem, lambda = %.2f\n', lambda)
fprintf('Lower-branch solution:  max u = %.6f\n', max(u_low))
fprintf('Upper-branch solution:  max u = %.6f\n', max(u_up))

figure
plot(u_low, 'b-', 'LineWidth', 2), hold on
plot(u_up, 'r--', 'LineWidth', 2)
legend('lower branch (init u = 0)', 'upper branch (init u = 20x(1-x))', ...
       'Location', 'north')
xlabel('x'), ylabel('u(x)')
title('Two solutions of the Bratu problem,  \lambda = 1')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex11_bratu.png'), 'Resolution', 150)
