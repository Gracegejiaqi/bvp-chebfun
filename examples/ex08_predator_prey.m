%% Example 8: Predator–prey model (Lotka–Volterra)
%
%   x'(t) =  alpha x - beta x y,     x(0) = 10,
%   y'(t) = -gamma y + delta x y,    y(0) = 5,
%
% with alpha = 1.0, beta = 0.1, gamma = 1.5, delta = 0.075.

alpha = 1.0;    % prey growth rate
beta  = 0.1;    % predation rate
gamma = 1.5;    % predator death rate
delta = 0.075;  % predator efficiency

% Define system of ODEs in Chebfun, t in [0, 30]
N = chebop(0, 30);
N.op = @(t, u) [ diff(u{1}) - ( alpha*u{1} - beta*u{1}.*u{2} );
                 diff(u{2}) - ( -gamma*u{2} + delta*u{1}.*u{2} ) ];

% Initial conditions: x(0)=10, y(0)=5
N.lbc = @(u) [ u{1} - 10; u{2} - 5 ];

u = N \ 0;

x = u{1};  % prey
y = u{2};  % predator

% Trajectories over time
figure
plot(x, 'b-', 'LineWidth', 2), hold on
plot(y, 'r--', 'LineWidth', 2)
legend('Prey (x)', 'Predator (y)')
xlabel('Time t'), ylabel('Population density')
title('Predator-Prey Dynamics (Lotka-Volterra with Chebfun)')
grid on

figdir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
exportgraphics(gcf, fullfile(figdir, 'ex08_lotka_volterra_time.png'), 'Resolution', 150)

% Phase-plane plot
figure
plot(x, y, 'k-', 'LineWidth', 2)
xlabel('Prey population (x)')
ylabel('Predator population (y)')
title('Phase-plane trajectory')
grid on
exportgraphics(gcf, fullfile(figdir, 'ex08_lotka_volterra_phase.png'), 'Resolution', 150)
