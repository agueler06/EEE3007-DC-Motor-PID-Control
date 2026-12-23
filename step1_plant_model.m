%% Step 1: Armature-Controlled DC Motor Speed Model (Open-Loop Analysis)
% Physical benchmark parameters adapted from:
%   - K. Ogata, "Modern Control Engineering", 5th ed., Pearson (Sec. 3-6)
%   - N. S. Nise, "Control Systems Engineering", 8th ed., Wiley (Sec. 2.8)
%   - University of Michigan / CMU Control Tutorials for MATLAB (DC Motor Speed)
%
% Inputs:
%   u(t) = v_a(t)  [V]     Armature voltage (control input)
%   d(t) = T_L(t)  [N*m]   External load torque (disturbance input)
% States:
%   x1(t) = i_a(t) [A]     Armature current
%   x2(t) = w(t)   [rad/s] Rotor angular velocity
% Output:
%   y(t)  = w(t)   [rad/s] Rotor angular velocity

if exist('RUN_ALL_MODE', 'var') && RUN_ALL_MODE
    clearvars -except RUN_ALL_MODE;
else
    clear; clc; close all;
end

%% 1. Physical Parameters (SI Units)
J  = 0.01;   % Rotor moment of inertia [kg*m^2]
b  = 0.1;    % Viscous friction constant [N*m*s/rad]
Ke = 0.01;   % Back-EMF constant [V*s/rad]
Kt = 0.01;   % Motor torque constant [N*m/A]
Ra = 1.0;    % Armature resistance [Ohm]
La = 0.5;    % Armature inductance [H]

%% 2. State-Space Representation: xdot = A*x + B*u + Bd*d, y = C*x + D*u
A  = [-Ra/La, -Ke/La;
       Kt/J,  -b/J];
B  = [1/La;
      0];
Bd = [0;
      -1/J];
C  = [0, 1];
D  = 0;

sys_ss   = ss(A, B, C, D);
sys_dist = ss(A, Bd, C, D);

%% 3. Eigenvalues, Transfer Functions, Poles, Zeros, and Stability
eig_A = eig(A);
G     = tf(sys_ss);      % Plant transfer function: Omega(s) / Va(s)
Gd    = tf(sys_dist);    % Disturbance transfer function: Omega(s) / TL(s)

p_ol  = pole(G);
z_ol  = zero(G);
dc_ol = dcgain(G);
[wn_ol, zeta_ol] = damp(G);

fprintf('=== STEP 1: OPEN-LOOP DC MOTOR MODEL ===\n');
fprintf('State Matrix A:\n'); disp(A);
fprintf('Input Matrix B:\n'); disp(B);
fprintf('Disturbance Matrix Bd:\n'); disp(Bd);
fprintf('Output Matrix C:\n'); disp(C);
fprintf('Feedthrough Matrix D: %g\n\n', D);

fprintf('Eigenvalues of A:\n');
for k = 1:length(eig_A)
    fprintf('  lambda_%d = %.6f\n', k, eig_A(k));
end

fprintf('\nPlant Transfer Function G(s) = Omega(s)/Va(s):\n');
disp(G);
fprintf('Disturbance Transfer Function Gd(s) = Omega(s)/TL(s):\n');
disp(Gd);

fprintf('Open-loop poles:  %.6f, %.6f rad/s\n', p_ol(1), p_ol(2));
if isempty(z_ol)
    fprintf('Open-loop zeros:  None (strictly proper, relative degree 2)\n');
else
    fprintf('Open-loop zeros:  %s\n', mat2str(z_ol));
end
fprintf('Open-loop DC gain: %.6f rad/(s*V)\n', dc_ol);
fprintf('Open-loop natural frequencies: %.4f, %.4f rad/s\n', wn_ol(1), wn_ol(2));
fprintf('Open-loop damping ratios:      %.4f, %.4f\n', zeta_ol(1), zeta_ol(2));
fprintf('Effective 2nd-order zeta_OL:   %.4f (overdamped)\n', ...
    -sum(eig_A) / (2 * sqrt(prod(eig_A))));

if all(real(eig_A) < 0)
    fprintf('BIBO & Internal Stability: ASYMPTOTICALLY STABLE (all Re(lambda) < 0)\n');
else
    fprintf('Stability: UNSTABLE or MARGINALLY STABLE\n');
end

%% 4. Open-Loop Unit Step Response Metrics
info_ol = stepinfo(G);
ess_ol  = abs(1 - dc_ol) * 100; % Unit step tracking error [%]
fprintf('\nOpen-Loop Unit Step Metrics:\n');
fprintf('  Steady-state value: %.4f rad/s (Error = %.2f%%)\n', dc_ol, ess_ol);
fprintf('  Rise time (10-90%%): %.4f s\n', info_ol.RiseTime);
fprintf('  Settling time (2%%): %.4f s\n', info_ol.SettlingTime);
fprintf('  Overshoot:          %.2f %%\n', info_ol.Overshoot);

%% 5. Save Open-Loop Diagnostic Plot
fig = figure('Name', 'Fig 1: Open-Loop Model', 'Color', 'w', 'Position', [60 120 900 380]);
subplot(1, 2, 1);
[y_ol, t_ol] = step(G, 3.0);
plot(t_ol, y_ol, 'b-', 'LineWidth', 1.8); hold on;
yline(dc_ol, 'k--', 'LineWidth', 1.1);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('Open-Loop Unit Step Response (v_a = 1 V)');
legend('Open-loop \omega(t)', sprintf('Final value = %.3f rad/s', dc_ol), 'Location', 'southeast');

subplot(1, 2, 2);
hold on; grid on;
xline(0, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
yline(0, 'k:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
h_p = plot(real(p_ol), imag(p_ol), 'rx', 'MarkerSize', 11, 'LineWidth', 2.2);
text(p_ol(2) - 0.6, 0.55, sprintf('p_1 = %.2f', p_ol(2)), 'FontSize', 9, 'Color', [0.7 0 0], 'FontWeight', 'bold');
text(p_ol(1) - 0.8, 0.55, sprintf('p_2 = %.2f', p_ol(1)), 'FontSize', 9, 'Color', [0.7 0 0], 'FontWeight', 'bold');
xlim([-12, 2]); ylim([-3, 3]);
xlabel('Real Axis (s^{-1})'); ylabel('Imaginary Axis (s^{-1})');
title('Open-Loop Pole-Zero Map (No Finite Zeros)');
legend(h_p, 'Open-loop poles (OLHP)', 'Location', 'southwest');

outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir); mkdir(outDir); end
exportgraphics(fig, fullfile(outDir, 'fig1_open_loop.png'), 'Resolution', 300);
fprintf('\nSaved %s\n', fullfile(outDir, 'fig1_open_loop.png'));
