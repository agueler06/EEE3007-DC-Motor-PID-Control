%% Optional Numerical Exercise: Forward Euler Implementation & Verification
% Implements the 4-state closed-loop differential equations of the PID-controlled
% DC motor from scratch using explicit Forward Euler integration:
%     x_{k+1} = x_k + dt * f(t_k, x_k)
%
% Justifies the time step dt via eigenvalue stability analysis:
%     |1 + lambda_i * dt| < 1  =>  dt_max = min_i (-2 * Re(lambda_i) / |lambda_i|^2)
% Compares primary step dt1 = 0.005 s against:
%   (1) MATLAB ode45 (high-accuracy adaptive Runge-Kutta reference), and
%   (2) Smaller step dt2 = 0.0005 s (10x refinement verifying O(dt) convergence).

if exist('RUN_ALL_MODE', 'var') && RUN_ALL_MODE
    clearvars -except RUN_ALL_MODE;
else
    clear; clc; close all;
end

%% 1. Load Plant & Root-Locus PID Parameters
if ~isfile('pid_rootlocus_params.mat')
    run('step2_3_pid_root_locus.m');
end
load('pid_rootlocus_params.mat');

%% 2. Closed-Loop Linear State-Space Matrix A_cl & Forward Euler Stability Bound
% States: x = [i_a; omega; z_I; z_D], input: r(t) = 1 rad/s
% u = (Kp + Kd/Tf)*(r - omega) + Ki*z_I - (Kd/Tf)*z_D
K_eff = Kp + Kd / Tf;
A_cl = [ A(1,1),  A(1,2) - B(1)*K_eff,  B(1)*Ki,  -B(1)*(Kd/Tf);
         A(2,1),  A(2,2) - B(2)*K_eff,  B(2)*Ki,  -B(2)*(Kd/Tf);
         0,      -1,                    0,         0;
         0,      -1/Tf,                 0,        -1/Tf ];
B_cl = [ B(1)*K_eff; B(2)*K_eff; 1; 1/Tf ];

eig_cl   = eig(A_cl);
dt_bounds = -2 * real(eig_cl) ./ (abs(eig_cl).^2);
[dt_max, idx_stiff] = min(dt_bounds);
tau_min  = 1 / abs(eig_cl(idx_stiff));

fprintf('=== OPTIONAL NUMERICAL EXERCISE: FORWARD EULER ===\n');
fprintf('Closed-loop eigenvalues and per-mode Forward Euler stability bounds:\n');
for k = 1:length(eig_cl)
    fprintf('  lambda_%d = %8.4f %+8.4fj  |  dt_max = %.5f s\n', ...
        k, real(eig_cl(k)), imag(eig_cl(k)), dt_bounds(k));
end
fprintf('Governing fastest mode: lambda = %.4f rad/s (tau_min = %.4f s)\n', ...
    real(eig_cl(idx_stiff)), tau_min);
fprintf('Theoretical Forward Euler stability limit: dt_max = %.5f s (%.2f ms)\n\n', ...
    dt_max, dt_max*1000);

%% 3. Run Forward Euler (dt1, dt2) and Reference ODE45
t_end = 2.0;
x0    = [0; 0; 0; 0];
r_val = 1.0;

dt1 = 0.005;    % Primary step: ~tau_min / 4.2, ~dt_max / 8.5
dt2 = 0.0005;   % Refined step: dt1 / 10 (verifies O(dt) first-order convergence)
dt_bad = 0.045; % Above dt_max (42.27 ms) -> demonstrates numerical instability

[t_e1, X_e1] = forward_euler_cl(A_cl, B_cl, x0, r_val, t_end, dt1);
[t_e2, X_e2] = forward_euler_cl(A_cl, B_cl, x0, r_val, t_end, dt2);
[~,    X_bad] = forward_euler_cl(A_cl, B_cl, x0, r_val, t_end, dt_bad);

% High-accuracy reference solution using MATLAB ode45
ode_opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);
sol_ode  = ode45(@(t, x) A_cl * x + B_cl * r_val, [0, t_end], x0, ode_opts);

% Evaluate exact ode45 solution on the exact Forward Euler time grids
X_ref_1 = deval(sol_ode, t_e1)';
X_ref_2 = deval(sol_ode, t_e2)';

err_w1 = abs(X_e1(:, 2) - X_ref_1(:, 2));
err_w2 = abs(X_e2(:, 2) - X_ref_2(:, 2));

max_err_1 = max(err_w1);
rms_err_1 = sqrt(mean(err_w1.^2));
max_err_2 = max(err_w2);
rms_err_2 = sqrt(mean(err_w2.^2));

conv_ratio_max = max_err_1 / max_err_2;
conv_ratio_rms = rms_err_1 / rms_err_2;

% Step metrics comparison
st_ode = stepinfo(X_ref_2(:, 2), t_e2, 1.0);
st_e1  = stepinfo(X_e1(:, 2),    t_e1, 1.0);
st_e2  = stepinfo(X_e2(:, 2),    t_e2, 1.0);

fprintf('--- Accuracy Comparison vs. ODE45 Reference ---\n');
fprintf('  Method                 | Max |e_w| (rad/s) | RMS e_w (rad/s) | OS (%%) | T_s (s)\n');
fprintf('  -----------------------+-------------------+-----------------+--------+--------\n');
fprintf('  ODE45 (RelTol=1e-10)   |     0.000000      |    0.000000     | %5.2f  | %6.4f\n', ...
    st_ode.Overshoot, st_ode.SettlingTime);
fprintf('  Forward Euler dt=5ms   |     %.6f      |    %.6f     | %5.2f  | %6.4f\n', ...
    max_err_1, rms_err_1, st_e1.Overshoot, st_e1.SettlingTime);
fprintf('  Forward Euler dt=0.5ms |     %.6f      |    %.6f     | %5.2f  | %6.4f\n', ...
    max_err_2, rms_err_2, st_e2.Overshoot, st_e2.SettlingTime);
fprintf('\nError reduction ratio (dt1/dt2 = 10x):\n');
fprintf('  Max error ratio = %.2fx  |  RMS error ratio = %.2fx  (Theoretical O(dt): 10.0x)\n', ...
    conv_ratio_max, conv_ratio_rms);
fprintf('Instability verification at dt = 45 ms (> 42.27 ms): max |w| = %.2e rad/s (DIVERGES!)\n', ...
    max(abs(X_bad(:, 2))));

%% 4. Generate Figure 7: Forward Euler vs. ODE45 Comparison & Error Plot
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir); mkdir(outDir); end

fig7 = figure('Name', 'Fig 7: Forward Euler vs. ode45', 'Color', 'w', 'Position', [240 80 940 390]);

% (a) Output trajectories overlay
subplot(1, 2, 1);
plot(t_e2, X_ref_2(:, 2), 'k-',  'LineWidth', 2.0); hold on;
plot(t_e1, X_e1(:, 2),    'r--', 'LineWidth', 1.7);
plot(t_e2, X_e2(:, 2),    'b:',  'LineWidth', 1.8);
yline(1.0, 'Color', [0.5 0.5 0.5], 'LineStyle', ':', 'LineWidth', 0.9);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('Closed-Loop Response: Forward Euler vs. ode45');
legend('ode45 (reference)', ...
       sprintf('Forward Euler \\Deltat = 5 ms (OS=%.2f%%)', st_e1.Overshoot), ...
       sprintf('Forward Euler \\Deltat = 0.5 ms (OS=%.2f%%)', st_e2.Overshoot), ...
       'Location', 'southeast');
ylim([0 1.2]);

% (b) Absolute error vs. ode45 on log scale (shows exact 10x O(dt) scaling)
subplot(1, 2, 2);
semilogy(t_e1(2:end), max(err_w1(2:end), 1e-12), 'r-',  'LineWidth', 1.6); hold on;
semilogy(t_e2(2:end), max(err_w2(2:end), 1e-12), 'b--', 'LineWidth', 1.6);
grid on;
xlabel('Time (s)'); ylabel('|\omega_{Euler}(t) - \omega_{ode45}(t)| [rad/s]');
title('Absolute Integration Error (First-Order O(\Deltat) Scaling)');
legend(sprintf('\\Deltat = 5 ms (Max = %.2e)', max_err_1), ...
       sprintf('\\Deltat = 0.5 ms (Max = %.2e, %.1f\\times smaller)', max_err_2, conv_ratio_max), ...
       'Location', 'northeast');
ylim([1e-7, 1e-1]);

exportgraphics(fig7, fullfile(outDir, 'fig7_forward_euler.png'), 'Resolution', 300);
fprintf('\nSaved fig7_forward_euler.png\n');

%% Local Forward Euler Integrator
function [t_vec, X] = forward_euler_cl(A_cl, B_cl, x0, r_val, t_end, dt)
    N = round(t_end / dt);
    t_vec = (0:N)' * dt;
    X = zeros(N + 1, length(x0));
    X(1, :) = x0';
    for k = 1:N
        xk = X(k, :)';
        dxdt = A_cl * xk + B_cl * r_val;
        X(k + 1, :) = (xk + dt * dxdt)';
    end
end
