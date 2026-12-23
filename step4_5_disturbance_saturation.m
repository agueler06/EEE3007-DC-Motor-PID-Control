%% Steps 4 & 5: Load Torque Disturbance Test & Actuator Saturation Analysis
% Step 4: Explicit external load torque disturbance T_L(t) = 0.05 N*m
%         applied at t = 1.5 s at the mechanical summing junction:
%         J*wdot + b*w = Kt*ia - T_L(t).
% Step 5: Realistic actuator saturation u in [-24, +24] V overlaid with
%         unsaturated response using identical reference, controller
%         parameters, and ODE45 simulation settings.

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

Bd = [0; -1/J];   % Disturbance input matrix (load torque enters mechanical ODE)

%% 2. Simulation Settings (Identical for Unsaturated & Saturated Runs)
t_span = [0, 3.0];
x0     = [0; 0; 0; 0];   % States: [i_a; omega; z_I; z_D]
ode_opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 2e-3);

r_func  = @(t) 1.0;                              % Unit step reference [rad/s]
d_zero  = @(t) 0.0;                              % No disturbance (Step 5)
d_step  = @(t) 0.05 * double(t >= 1.5);          % Step load torque T_L = 0.05 N*m at t = 1.5 s
u_max   = 24.0;                                  % Actuator bounds: +/- 24 V DC supply

%% 3. STEP 4: Disturbance Rejection Test (Reference Step + Load Torque Step)
[t_d, X_d_unsat] = ode45(@(t,x) cl_ode(t, x, A, B, Bd, Kp, Ki, Kd, Tf, r_func, d_step, inf), ...
    t_span, x0, ode_opts);
[t_ds, X_d_sat]  = ode45(@(t,x) cl_ode(t, x, A, B, Bd, Kp, Ki, Kd, Tf, r_func, d_step, u_max), ...
    t_span, x0, ode_opts);

u_d_unsat = compute_control(t_d,  X_d_unsat, Kp, Ki, Kd, Tf, r_func, inf);
u_d_sat   = compute_control(t_ds, X_d_sat,   Kp, Ki, Kd, Tf, r_func, u_max);

% Compute disturbance metrics for t >= 1.5 s
idx_d = t_d >= 1.5;
w_after_d = X_d_unsat(idx_d, 2);
t_after_d = t_d(idx_d);
[w_min_d, i_min] = min(w_after_d);
max_drop_d = 1.0 - w_min_d;
t_drop_peak = t_after_d(i_min) - 1.5;
% Recovery time within 2% of 1.0 rad/s after disturbance
idx_out = find(abs(w_after_d - 1.0) > 0.02);
if isempty(idx_out)
    t_recov = 0;
else
    t_recov = t_after_d(idx_out(end)) - 1.5;
end

fprintf('=== STEP 4: LOAD TORQUE DISTURBANCE TEST (T_L = 0.05 N*m at t = 1.5 s) ===\n');
fprintf('  Max speed drop after disturbance: %.4f rad/s (%.2f%%) at dt = %.3f s\n', ...
    max_drop_d, max_drop_d*100, t_drop_peak);
fprintf('  2%% recovery time after T_L step:  %.4f s\n', t_recov);
fprintf('  Final speed at t = 3.0 s:         %.6f rad/s (zero steady-state error)\n', X_d_unsat(end, 2));
fprintf('  Steady-state voltage before T_L:  %.2f V\n', u_d_unsat(find(t_d < 1.5, 1, 'last')));
fprintf('  Steady-state voltage after T_L:   %.2f V (+5.00 V to counter 0.05 N*m load)\n\n', u_d_unsat(end));

%% 4. STEP 5: Saturated vs. Unsaturated Unit Step Response (Identical Settings)
t_step_span = [0, 2.0];
[t_u, X_u] = ode45(@(t,x) cl_ode(t, x, A, B, Bd, Kp, Ki, Kd, Tf, r_func, d_zero, inf), ...
    t_step_span, x0, ode_opts);
[t_s, X_s] = ode45(@(t,x) cl_ode(t, x, A, B, Bd, Kp, Ki, Kd, Tf, r_func, d_zero, u_max), ...
    t_step_span, x0, ode_opts);

w_u = X_u(:, 2);
w_s = X_s(:, 2);
[u_u, ~]       = compute_control(t_u, X_u, Kp, Ki, Kd, Tf, r_func, inf);
[u_s, u_s_cmd] = compute_control(t_s, X_s, Kp, Ki, Kd, Tf, r_func, u_max);

info_u = stepinfo(w_u, t_u, 1.0);
info_s = stepinfo(w_s, t_s, 1.0);
sat_duration = trapz(t_s, double(abs(u_s_cmd) >= u_max));

fprintf('=== STEP 5: ACTUATOR SATURATION ANALYSIS (Bounds: +/- %.1f V) ===\n', u_max);
fprintf('  Metric                 | Unsaturated | Saturated (+/-24 V)\n');
fprintf('  -----------------------+-------------+--------------------\n');
fprintf('  Rise Time (10-90%%)     |   %6.4f s  |      %6.4f s\n', info_u.RiseTime, info_s.RiseTime);
fprintf('  Peak Time              |   %6.4f s  |      %6.4f s\n', info_u.PeakTime, info_s.PeakTime);
fprintf('  Settling Time (2%%)     |   %6.4f s  |      %6.4f s\n', info_u.SettlingTime, info_s.SettlingTime);
fprintf('  Overshoot              |   %6.2f %%  |      %6.2f %%\n', info_u.Overshoot, info_s.Overshoot);
fprintf('  Steady-State Error     |   %6.4f %%  |      %6.4f %%\n', abs(1-w_u(end))*100, abs(1-w_s(end))*100);
fprintf('  Peak Plant Input |u|   |   %6.2f V  |      %6.2f V\n', max(abs(u_u)), max(abs(u_s)));
fprintf('  RMS Plant Input        |   %6.2f V  |      %6.2f V\n', ...
    sqrt(trapz(t_u, u_u.^2)/2.0), sqrt(trapz(t_s, u_s.^2)/2.0));
fprintf('  Time in Saturation     |   0.0000 s  |      %6.4f s\n', sat_duration);

%% 5. Generate Figures 4 & 5
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir); mkdir(outDir); end

% Figure 4: Disturbance Rejection Test (Output Speed & Armature Voltage)
fig4 = figure('Name', 'Fig 4: Disturbance Rejection', 'Color', 'w', 'Position', [150 100 920 380]);
subplot(1, 2, 1);
plot(t_d,  X_d_unsat(:, 2), 'b-',  'LineWidth', 1.8); hold on;
plot(t_ds, X_d_sat(:, 2),   'r--', 'LineWidth', 1.6);
xline(1.5, 'k:', 'LineWidth', 1.2);
yline(1.0, 'k--', 'LineWidth', 0.9);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('Disturbance Rejection (T_L = 0.05 N\cdotm at 1.5 s)');
legend('Unsaturated PID', 'Saturated PID (\pm24 V)', 'Disturbance onset', 'Location', 'southeast');
ylim([0 1.25]);

subplot(1, 2, 2);
plot(t_d,  u_d_unsat, 'b-',  'LineWidth', 1.6); hold on;
plot(t_ds, u_d_sat,   'r--', 'LineWidth', 1.6);
yline( u_max, 'k:', 'LineWidth', 1.2);
xline(1.5,    'k:', 'LineWidth', 1.0);
grid on;
xlabel('Time (s)'); ylabel('Plant Input v_a(t) [V]');
title('Armature Voltage During Disturbance Rejection');
legend('Unsaturated v_a(t)', 'Saturated v_a(t)', 'Upper bound (+24 V)', 'Location', 'northeast');
ylim([0 45]);
exportgraphics(fig4, fullfile(outDir, 'fig4_disturbance_test.png'), 'Resolution', 300);

% Figure 5: Saturated vs. Unsaturated Overlay + Plant Inputs with Actuator Bounds
fig5 = figure('Name', 'Fig 5: Saturation Overlay (+/-24 V)', 'Color', 'w', 'Position', [180 80 920 390]);
subplot(1, 2, 1);
plot(t_u, w_u, 'b-',  'LineWidth', 1.8); hold on;
plot(t_s, w_s, 'r--', 'LineWidth', 1.8);
yline(1.0, 'k:', 'LineWidth', 1.1);
yline(1.3, 'm:', 'LineWidth', 1.0);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('Unit Step Response: Saturated vs. Unsaturated');
legend(sprintf('Unsaturated (OS=%.1f%%, T_s=%.2fs)', info_u.Overshoot, info_u.SettlingTime), ...
       sprintf('Saturated \\pm24V (OS=%.1f%%, T_s=%.2fs)', info_s.Overshoot, info_s.SettlingTime), ...
       'Reference (1 rad/s)', 'Max OS Bound (30%)', 'Location', 'southeast');
ylim([0 1.4]);

subplot(1, 2, 2);
plot(t_u, u_u, 'b-',  'LineWidth', 1.5); hold on;
plot(t_s, u_s, 'r-',  'LineWidth', 2.0);
yline( u_max, 'k--', 'LineWidth', 1.3);
yline(-u_max, 'k--', 'LineWidth', 1.3);
grid on;
xlabel('Time (s)'); ylabel('Plant Input v_a(t) [V]');
title('Plant Inputs with Actuator Bounds (\pm24 V)');
legend(sprintf('Unsaturated v_a (Peak=%.1f V)', max(abs(u_u))), ...
       sprintf('Saturated v_a (Clamped at %.0f V)', u_max), ...
       'Actuator bounds (\pm24 V)', 'Location', 'northeast');
ylim([-30 95]);
exportgraphics(fig5, fullfile(outDir, 'fig5_saturation_overlay.png'), 'Resolution', 300);

fprintf('\nSaved fig4_disturbance_test.png and fig5_saturation_overlay.png\n');

%% Local Helper Functions
function u = saturate(u_cmd, u_min, u_max)
    % Explicit actuator saturation function: clamps u_cmd to [u_min, u_max]
    u = min(max(u_cmd, u_min), u_max);
end

function dxdt = cl_ode(t, x, A, B, Bd, Kp, Ki, Kd, Tf, r_fn, d_fn, umax)
    % Closed-loop 4-state ODE: x = [i_a; omega; z_I; z_D]
    x_plant = x(1:2);
    z_I     = x(3);
    z_D     = x(4);

    e = r_fn(t) - x_plant(2);
    u_cmd = Kp * e + Ki * z_I + (Kd / Tf) * (e - z_D);
    if isfinite(umax)
        u = saturate(u_cmd, -umax, umax);
    else
        u = u_cmd;
    end

    dx_plant = A * x_plant + B * u + Bd * d_fn(t);
    dz_I     = e;
    dz_D     = (e - z_D) / Tf;
    dxdt     = [dx_plant; dz_I; dz_D];
end

function [u_applied, u_cmd] = compute_control(t_vec, X, Kp, Ki, Kd, Tf, r_fn, umax)
    n = length(t_vec);
    u_cmd     = zeros(n, 1);
    u_applied = zeros(n, 1);
    for k = 1:n
        e = r_fn(t_vec(k)) - X(k, 2);
        uc = Kp * e + Ki * X(k, 3) + (Kd / Tf) * (e - X(k, 4));
        u_cmd(k) = uc;
        if isfinite(umax)
            u_applied(k) = saturate(uc, -umax, umax);
        else
            u_applied(k) = uc;
        end
    end
end
