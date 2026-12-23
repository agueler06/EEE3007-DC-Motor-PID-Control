%% Master Script: Run Entire DC Motor PID Control Project
% Runs all project scripts sequentially and regenerates all figures in ./figures/
% Usage: Simply run `run_all` in MATLAB from this folder.

clear; clc; close all;
RUN_ALL_MODE = true;  % Keeps all figures open and preserves full console output
fprintf('==============================================================\n');
fprintf('  DC MOTOR SPEED PID CONTROL PROJECT - FULL REPRODUCIBLE RUN  \n');
fprintf('==============================================================\n\n');

run('step1_plant_model.m');
run('step2_3_pid_root_locus.m');
run('step4_5_disturbance_saturation.m');
run('step6_pid_tuner_comparison.m');
run('step7_forward_euler.m');

clear RUN_ALL_MODE;
fprintf('\n==============================================================\n');
fprintf('  ALL STEPS COMPLETED! All 7 figures open & saved in ./figures/\n');
fprintf('==============================================================\n');
