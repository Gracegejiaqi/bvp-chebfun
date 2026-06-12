%% Run all examples and experiments, saving figures to figures/.
% Requires Chebfun on the MATLAB path (https://www.chebfun.org).
% Run from the repository root:  >> run_all

clear; clc; close all

scripts = { ...
    'examples/ex01_nonlinear_bvp.m'
    'examples/ex02_nonlinear_homogeneous.m'
    'examples/ex03_nonlinear_inhomogeneous.m'
    'examples/ex04_bvp_system.m'
    'examples/ex05_exact_vs_numerical.m'
    'examples/ex06_singular_sturm_liouville.m'
    'examples/ex07_lorenz.m'
    'examples/ex08_predator_prey.m'
    'experiments/ex09_convergence_study.m'
    'experiments/ex10_sturm_liouville_eigs.m'
    'experiments/ex11_bratu.m'
    'experiments/ex12_boundary_layer.m'
    };

for s = 1:numel(scripts)
    fprintf('\n========== %s ==========\n', scripts{s});
    tic
    run(scripts{s});
    fprintf('---- %s finished in %.1f s\n', scripts{s}, toc);
    close all
end
