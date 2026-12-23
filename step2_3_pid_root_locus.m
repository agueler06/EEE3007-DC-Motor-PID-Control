%% Steps 2 & 3: PID Controller Design via Root Locus, Step Metrics & Control Effort
% Designs a PID controller for the DC motor speed plant G(s) using the
% Root Locus angle and magnitude criteria to place dominant closed-loop poles
% at s_d = -6 +/- j6 (zeta = 0.707 in [0.6, 0.8], wn = 8.485 rad/s).
%
% Also compares the ideal PID against a physically realizable filtered PID
% (Tf = 0.02 s, N = 50 rad/s) so control effort u(t) is finite and realistic.

if exist('RUN_ALL_MODE', 'var') && RUN_ALL_MODE
    clearvars -except RUN_ALL_MODE;
else
    clear; clc; close all;
end

%% 1. Plant Definition (from Step 1)
J = 0.01; b = 0.1; Ke = 0.01; Kt = 0.01; Ra = 1.0; La = 0.5;
A = [-Ra/La, -Ke/La; Kt/J, -b/J];
B = [1/La; 0];
C = [0, 1];
D = 0;
G = tf(ss(A, B, C, D));

%% 2. Root Locus Design Specifications & Analytical Pole-Zero Placement
zeta_des = sqrt(2)/2;          % 0.7071 (center of [0.6, 0.8])
sigma_d  = 6.0;                % Midpoint of open-loop poles (-2.0025, -9.9975)
wd       = sigma_d * sqrt(1 - zeta_des^2) / zeta_des;  % 6.0 rad/s
sd       = -sigma_d + 1j*wd;   % Desired dominant closed-loop pole: -6 + j6
wn_des   = abs(sd);            % 8.4853 rad/s

% Place first PID zero to nearly cancel slow plant pole p1 = -2.0025
z1 = 2.0;

% Compute angle deficiency at s_d using Root Locus angle condition:
% sum(angle(zeros)) - sum(angle(poles)) = -180 deg
p_ol = pole(G);
ang_poles = angle(sd - 0) + angle(sd - p_ol(1)) + angle(sd - p_ol(2));
ang_z1    = angle(sd + z1);
ang_z2    = mod(ang_poles - pi - ang_z1, 2*pi);  % Required angle from zero -z2
z2        = sigma_d + wd / tan(ang_z2);          % Exact zero location

% Compute gain Kd using Root Locus magnitude condition: |Kd * L0(sd)| = 1
s = tf('s');
L0 = ((s + z1)*(s + z2) / s) * G;
Kd = 1 / abs(evalfr(L0, sd));
Kp = Kd * (z1 + z2);
Ki = Kd * z1 * z2;

% Practical derivative filter time constant (pole at -1/Tf = -50 rad/s)
Tf = 0.02;

C_ideal = pid(Kp, Ki, Kd);       % Ideal PID (for pure Root Locus)
C_filt  = pid(Kp, Ki, Kd, Tf);   % Filtered PID (physically realizable)

% Closed-loop transfer functions:
% T(s) = Y(s)/R(s)  (output tracking)
% U(s) = U(s)/R(s)  (control effort transfer function = C / (1 + C*G))
T_ideal = feedback(C_ideal * G, 1);
T_filt  = feedback(C_filt  * G, 1);
U_filt  = feedback(C_filt, G);

%% 3. Print Design Results & Verify Objectives
fprintf('=== STEP 2: ROOT LOCUS PID CONTROLLER DESIGN ===\n');
fprintf('Desired dominant pole: s_d = %.4f +/- j%.4f (zeta = %.4f, wn = %.4f rad/s)\n', ...
    real(sd), imag(sd), zeta_des, wn_des);
fprintf('Zero z1 (near slow pole):  z1 = %.4f\n', z1);
fprintf('Required angle from z2:    %.4f deg\n', rad2deg(ang_z2));
fprintf('Zero z2 (angle criterion): z2 = %.4f\n', z2);
fprintf('PID Gains (magnitude criterion):\n');
fprintf('  Kp = %.4f,  Ki = %.4f,  Kd = %.4f,  Tf = %.4f s (N = %.1f rad/s)\n\n', ...
    Kp, Ki, Kd, Tf, 1/Tf);

fprintf('--- Closed-Loop Poles & Damping (Ideal PID) ---\n');
[wn_id, zeta_id, p_id] = damp(T_ideal);
for k = 1:length(p_id)
    fprintf('  p_%d = %8.4f %+8.4fj  |  zeta = %.4f  |  wn = %.4f rad/s\n', ...
        k, real(p_id(k)), imag(p_id(k)), zeta_id(k), wn_id(k));
end

fprintf('\n--- Closed-Loop Poles & Damping (Filtered PID, Tf = %.3f s) ---\n', Tf);
[wn_fl, zeta_fl, p_fl] = damp(T_filt);
for k = 1:length(p_fl)
    fprintf('  p_%d = %8.4f %+8.4fj  |  zeta = %.4f  |  wn = %.4f rad/s\n', ...
        k, real(p_fl(k)), imag(p_fl(k)), zeta_fl(k), wn_fl(k));
end

%% 4. Step 3: Step-Response Metrics & Control Effort
t_end = 2.0;
t = linspace(0, t_end, 4001)';
y_ideal = step(T_ideal, t);
y_filt  = step(T_filt,  t);
u_filt  = step(U_filt,  t);

info_ideal = stepinfo(y_ideal, t, 1.0);
info_filt  = stepinfo(y_filt,  t, 1.0);

ess_ideal = abs(1 - dcgain(T_ideal)) * 100;
ess_filt  = abs(1 - dcgain(T_filt))  * 100;

u_peak = max(abs(u_filt));
u_ss   = u_filt(end);
u_rms  = sqrt(trapz(t, u_filt.^2) / t_end);
u_l2   = sqrt(trapz(t, u_filt.^2));

% Stability margins of filtered PID loop
[Gm, Pm, Wcg, Wcp] = margin(C_filt * G);

fprintf('\n=== STEP 3: STEP-RESPONSE METRICS & CONTROL EFFORT ===\n');
fprintf('Filtered PID (Tf = %.2f s) Unit Step Tracking:\n', Tf);
fprintf('  Rise Time (10-90%%):    %.4f s   (Ideal: %.4f s)\n', info_filt.RiseTime, info_ideal.RiseTime);
fprintf('  Peak Time:             %.4f s   (Ideal: %.4f s)\n', info_filt.PeakTime, info_ideal.PeakTime);
fprintf('  Settling Time (2%%):    %.4f s   (Ideal: %.4f s)\n', info_filt.SettlingTime, info_ideal.SettlingTime);
fprintf('  Overshoot:             %.2f %%   (Ideal: %.2f %%)  [Target <= 30%%]\n', info_filt.Overshoot, info_ideal.Overshoot);
fprintf('  Steady-State Error:    %.4f %%   (Ideal: %.4f %%) [Target <= 5%%]\n', ess_filt, ess_ideal);
fprintf('  Dominant Damping zeta: %.4f      (Ideal: %.4f)    [Target 0.6-0.8]\n', ...
    min(zeta_fl), min(zeta_id));
fprintf('  Gain Margin:           %.2f dB (at %.2f rad/s)\n', 20*log10(Gm), Wcg);
fprintf('  Phase Margin:          %.2f deg (at %.2f rad/s)\n', Pm, Wcp);

fprintf('\nControl Effort Metrics (Filtered PID, Unsaturated):\n');
fprintf('  Peak Voltage |u|_max:  %.2f V\n', u_peak);
fprintf('  Steady-State Voltage:  %.2f V  (= 1 / G(0) = 10.01 V)\n', u_ss);
fprintf('  RMS Control Effort:    %.2f V\n', u_rms);
fprintf('  L2 Norm ||u||_2:       %.2f V*sqrt(s)\n', u_l2);

%% 5. Generate Publication-Quality Figures
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir); mkdir(outDir); end

% Figure 2: Root Locus with Design Wedge (zeta = 0.6 to 0.8) & Closed-Loop Poles
fig2 = figure('Name', 'Fig 2: Root Locus PID', 'Color', 'w', 'Position', [90 100 760 500]);
hold on; grid on;

% Compute Root Locus branches explicitly for clean, high-resolution plotting
k_vec = [0, logspace(-4, 2.5, 2500)];
r_loc = rlocus(L0, k_vec);

% Shade design wedge (zeta in [0.6, 0.8]) in left-half plane
r_ray = 48;
th6 = acos(0.6); th8 = acos(0.8);
fill([0, -r_ray*cos(th6), -r_ray*cos(th8)], [0,  r_ray*sin(th6),  r_ray*sin(th8)], ...
    [0.88 0.95 0.88], 'EdgeColor', 'none', 'FaceAlpha', 0.55, 'DisplayName', 'Design wedge (\zeta \in [0.6, 0.8])');
fill([0, -r_ray*cos(th6), -r_ray*cos(th8)], [0, -r_ray*sin(th6), -r_ray*sin(th8)], ...
    [0.88 0.95 0.88], 'EdgeColor', 'none', 'FaceAlpha', 0.55, 'HandleVisibility', 'off');

% Draw zeta = 0.6 and zeta = 0.8 rays
for z_val = [0.6, 0.8]
    th = acos(z_val);
    plot([0, -r_ray*cos(th)], [0,  r_ray*sin(th)], '--', 'Color', [0.35 0.55 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
    plot([0, -r_ray*cos(th)], [0, -r_ray*sin(th)], '--', 'Color', [0.35 0.55 0.35], 'LineWidth', 1.0, 'HandleVisibility', 'off');
end
xline(0, 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
yline(0, 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');

% Plot Root Locus branches
colors_rl = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.49 0.18 0.56];
for br = 1:size(r_loc, 1)
    if br == 1
        plot(real(r_loc(br, :)), imag(r_loc(br, :)), '-', 'Color', colors_rl(br, :), ...
            'LineWidth', 1.8, 'DisplayName', 'Root locus branches of L_0(s)');
    else
        plot(real(r_loc(br, :)), imag(r_loc(br, :)), '-', 'Color', colors_rl(br, :), ...
            'LineWidth', 1.8, 'HandleVisibility', 'off');
    end
end

% Open-loop poles (x) and zeros (o) of L0(s)
p_L0 = pole(L0);
z_L0 = zero(L0);
plot(real(p_L0), imag(p_L0), 'bx', 'MarkerSize', 10, 'LineWidth', 2.0, 'DisplayName', 'Open-loop poles (0, -2.00, -10.00)');
plot(real(z_L0), imag(z_L0), 'bo', 'MarkerSize', 9, 'LineWidth', 1.8, 'MarkerFaceColor', 'w', 'DisplayName', 'PID zeros (-2.00, -36.00)');

% Highlight designed closed-loop poles (Ideal & Filtered dominant poles)
plot(real(p_id), imag(p_id), 'rs', 'MarkerSize', 9, 'LineWidth', 1.8, ...
    'DisplayName', 'Closed-loop poles (Ideal PID, K_d=1.0)');
plot(real(p_fl(abs(real(p_fl)) < 40)), imag(p_fl(abs(real(p_fl)) < 40)), ...
    'kd', 'MarkerSize', 8, 'LineWidth', 1.6, ...
    'DisplayName', 'Dominant poles (Filtered PID, T_f=0.02 s)');

xlim([-40, 3]); ylim([-18, 18]);
title('Root Locus of PID-Compensated DC Motor');
xlabel('Real Axis (s^{-1})'); ylabel('Imaginary Axis (s^{-1})');
text(-13.5, 16.0, '\zeta = 0.6', 'Color', [0.2 0.45 0.2], 'FontWeight', 'bold');
text(-23.5, 14.5, '\zeta = 0.8', 'Color', [0.2 0.45 0.2], 'FontWeight', 'bold');
legend('Location', 'southwest');
exportgraphics(fig2, fullfile(outDir, 'fig2_root_locus.png'), 'Resolution', 300);

% Figure 3: Unit Step Response & Control Effort
fig3 = figure('Name', 'Fig 3: Step & Control Effort', 'Color', 'w', 'Position', [120 80 920 380]);
subplot(1, 2, 1);
plot(t, y_filt, 'b-', 'LineWidth', 1.8); hold on;
plot(t, y_ideal, 'r--', 'LineWidth', 1.3);
yline(1.0, 'k:', 'LineWidth', 1.1);
yline(1.3, 'm:', 'LineWidth', 1.0);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('Closed-Loop Unit Step Response');
legend(sprintf('Filtered PID (OS=%.1f%%, T_s=%.2fs)', info_filt.Overshoot, info_filt.SettlingTime), ...
       sprintf('Ideal PID (OS=%.1f%%, T_s=%.2fs)', info_ideal.Overshoot, info_ideal.SettlingTime), ...
       'Reference (1 rad/s)', 'Max OS Bound (30%)', 'Location', 'southeast');
ylim([0 1.4]);

subplot(1, 2, 2);
plot(t, u_filt, 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8); hold on;
yline(u_ss, 'k--', 'LineWidth', 1.1);
grid on;
xlabel('Time (s)'); ylabel('Armature Voltage v_a(t) [V]');
title('Unsaturated Control Effort (Filtered PID)');
legend(sprintf('v_a(t) (Peak = %.1f V)', u_peak), ...
       sprintf('Steady-state = %.2f V', u_ss), 'Location', 'northeast');

exportgraphics(fig3, fullfile(outDir, 'fig3_step_and_effort.png'), 'Resolution', 300);

% Save designed controller parameters for Steps 4, 5, 6, and Forward Euler
save(fullfile(pwd, 'pid_rootlocus_params.mat'), 'J','b','Ke','Kt','Ra','La', ...
    'A','B','C','D','Kp','Ki','Kd','Tf','z1','z2');
fprintf('\nSaved fig2_root_locus.png, fig3_step_and_effort.png, and pid_rootlocus_params.mat\n');
