%% Step 6: Comparison Controller via MATLAB PID Tuner (pidtune)
% Generates a comparison PIDF controller using MATLAB's official PID Tuner
% algorithm (pidtune), and compares it against the analytical Root Locus PID
% in both time domain (step response & control effort) and frequency domain (Bode).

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

G    = tf(ss(A, B, C, D));
C_rl = pid(Kp, Ki, Kd, Tf);

%% 2. Generate Comparison Controller Using MATLAB PID Tuner (pidtune)
% Default balanced PIDF tuning (same algorithm as the interactive PID Tuner app)
[C_pt, info_pt] = pidtune(G, 'PIDF');

fprintf('=== STEP 6: COMPARISON WITH MATLAB PID TUNER (pidtune) ===\n');
fprintf('Root Locus PID:  Kp = %.4f, Ki = %.4f, Kd = %.4f, Tf = %.4f s\n', ...
    C_rl.Kp, C_rl.Ki, C_rl.Kd, C_rl.Tf);
fprintf('MATLAB pidtune:  Kp = %.4f, Ki = %.4f, Kd = %.4f, Tf = %.4f s\n', ...
    C_pt.Kp, C_pt.Ki, C_pt.Kd, C_pt.Tf);
fprintf('  pidtune Crossover Frequency: %.4f rad/s | Phase Margin: %.2f deg\n\n', ...
    info_pt.CrossoverFrequency, info_pt.PhaseMargin);

%% 3. Closed-Loop Analysis & Side-by-Side Metrics
T_rl = feedback(C_rl * G, 1);
U_rl = feedback(C_rl, G);
T_pt = feedback(C_pt * G, 1);
U_pt = feedback(C_pt, G);

t = linspace(0, 2.5, 5001)';
y_rl = step(T_rl, t);   u_rl = step(U_rl, t);
y_pt = step(T_pt, t);   u_pt = step(U_pt, t);

st_rl = stepinfo(y_rl, t, 1.0);
st_pt = stepinfo(y_pt, t, 1.0);

[Gm_rl, Pm_rl, ~, Wcp_rl] = margin(C_rl * G);
[Gm_pt, Pm_pt, ~, Wcp_pt] = margin(C_pt * G);

[~, zeta_rl, p_rl] = damp(T_rl);
[~, zeta_pt, p_pt] = damp(T_pt);

fprintf('--- Closed-Loop Poles (MATLAB pidtune) ---\n');
for k = 1:length(p_pt)
    fprintf('  p_%d = %8.4f %+8.4fj  |  zeta = %.4f\n', k, real(p_pt(k)), imag(p_pt(k)), zeta_pt(k));
end

fprintf('\n--- Side-by-Side Comparison (Unsaturated Unit Step) ---\n');
fprintf('  Metric                 | Root Locus PID | MATLAB pidtune\n');
fprintf('  -----------------------+----------------+----------------\n');
fprintf('  Rise Time (10-90%%)     |    %7.4f s   |    %7.4f s\n', st_rl.RiseTime, st_pt.RiseTime);
fprintf('  Settling Time (2%%)     |    %7.4f s   |    %7.4f s\n', st_rl.SettlingTime, st_pt.SettlingTime);
fprintf('  Overshoot              |    %7.2f %%   |    %7.2f %%\n', st_rl.Overshoot, st_pt.Overshoot);
fprintf('  Steady-State Error     |    %7.4f %%   |    %7.4f %%\n', abs(1-dcgain(T_rl))*100, abs(1-dcgain(T_pt))*100);
fprintf('  Min Damping Ratio zeta |    %7.4f     |    %7.4f\n', min(zeta_rl), min(zeta_pt));
fprintf('  Peak Control |u|_max   |    %7.2f V   |    %7.2f V\n', max(abs(u_rl)), max(abs(u_pt)));
fprintf('  RMS Control Effort     |    %7.2f V   |    %7.2f V\n', ...
    sqrt(trapz(t, u_rl.^2)/t(end)), sqrt(trapz(t, u_pt.^2)/t(end)));
fprintf('  Phase Margin           |    %7.2f deg |    %7.2f deg\n', Pm_rl, Pm_pt);
fprintf('  Gain Crossover Wcp     |    %7.2f r/s |    %7.2f r/s\n', Wcp_rl, Wcp_pt);
fprintf('  Gain Margin            |    %7.2f dB  |    %7.2f dB\n', 20*log10(Gm_rl), 20*log10(Gm_pt));

%% 4. Generate Figure 6: Time-Domain & Frequency-Domain Comparison
outDir = fullfile(pwd, 'figures');
if ~isfolder(outDir); mkdir(outDir); end

fig6 = figure('Name', 'Fig 6: MATLAB pidtune Comparison', 'Color', 'w', 'Position', [210 60 960 640]);

% (a) Unit Step Response Comparison
subplot(2, 2, 1);
plot(t, y_rl, 'b-',  'LineWidth', 1.8); hold on;
plot(t, y_pt, 'Color', [0.13 0.55 0.13], 'LineStyle', '--', 'LineWidth', 1.8);
yline(1.0, 'k:', 'LineWidth', 1.0);
grid on;
xlabel('Time (s)'); ylabel('\omega(t) [rad/s]');
title('(a) Unit Step Response Comparison');
legend(sprintf('Root Locus PID (OS=%.1f%%, T_s=%.2fs)', st_rl.Overshoot, st_rl.SettlingTime), ...
       sprintf('MATLAB pidtune (OS=%.1f%%, T_s=%.2fs)', st_pt.Overshoot, st_pt.SettlingTime), ...
       'Location', 'southeast');
ylim([0 1.25]);

% (b) Control Effort Comparison
subplot(2, 2, 2);
plot(t, u_rl, 'b-', 'LineWidth', 1.7); hold on;
plot(t, u_pt, 'Color', [0.13 0.55 0.13], 'LineStyle', '--', 'LineWidth', 1.7);
yline(24, 'r:', 'LineWidth', 1.2);
grid on;
xlabel('Time (s)'); ylabel('Armature Voltage v_a(t) [V]');
title('(b) Control Effort Comparison');
legend(sprintf('Root Locus PID (Peak=%.1f V)', max(abs(u_rl))), ...
       sprintf('MATLAB pidtune (Peak=%.1f V)', max(abs(u_pt))), ...
       'Actuator bound (+24 V)', 'Location', 'northeast');

% (c) Open-Loop Bode Magnitude
w_freq = logspace(-1, 3, 600);
[mag_rl, ph_rl] = bode(C_rl * G, w_freq);
[mag_pt, ph_pt] = bode(C_pt * G, w_freq);
mag_rl = squeeze(mag_rl); ph_rl = squeeze(ph_rl);
mag_pt = squeeze(mag_pt); ph_pt = squeeze(ph_pt);

subplot(2, 2, 3);
semilogx(w_freq, 20*log10(mag_rl), 'b-', 'LineWidth', 1.7); hold on;
semilogx(w_freq, 20*log10(mag_pt), 'Color', [0.13 0.55 0.13], 'LineStyle', '--', 'LineWidth', 1.7);
yline(0, 'k:', 'LineWidth', 1.0);
grid on;
xlabel('Frequency (rad/s)'); ylabel('Magnitude (dB)');
title('(c) Open-Loop Bode Magnitude |C(j\omega)G(j\omega)|');
legend(sprintf('Root Locus PID (\\omega_{cp}=%.2f rad/s)', Wcp_rl), ...
       sprintf('MATLAB pidtune (\\omega_{cp}=%.2f rad/s)', Wcp_pt), 'Location', 'southwest');

% (d) Open-Loop Bode Phase
subplot(2, 2, 4);
semilogx(w_freq, ph_rl, 'b-', 'LineWidth', 1.7); hold on;
semilogx(w_freq, ph_pt, 'Color', [0.13 0.55 0.13], 'LineStyle', '--', 'LineWidth', 1.7);
yline(-180, 'r:', 'LineWidth', 1.1);
grid on;
xlabel('Frequency (rad/s)'); ylabel('Phase (deg)');
title('(d) Open-Loop Bode Phase \angleC(j\omega)G(j\omega)');
legend(sprintf('Root Locus PID (PM=%.1f^\\circ)', Pm_rl), ...
       sprintf('MATLAB pidtune (PM=%.1f^\\circ)', Pm_pt), 'Location', 'southwest');

exportgraphics(fig6, fullfile(outDir, 'fig6_pid_tuner_comparison.png'), 'Resolution', 300);

fprintf('\nSaved fig6_pid_tuner_comparison.png\n');
