%% Question 3: Population Pharmokinetics (PopPK)
clc;
clear;
close all;

% Load original model and its variables
run('Stefanini_driver.m')

% Save model variables
p_base = p;
n_base = n;
dose_base = dose;
y0_base = y0;
options_base = options;
sstime_base = sstime;
endtime_base = endtime;

% Close the figures
close all;

% Set AbEx = 1
p_base.AbEx = 1;

% Generate 100 virtual patients
N = 100;

% Baseline means from the original model
mean_kcl_A = p_base.kcl_A;
mean_Vr = p_base.Vol_r;

% Standard deviations
SD_kcl_A = 0.45 * mean_kcl_A;
SD_Vr = 0.30 * mean_Vr;

% Generate normally distributed patient parameters
rng(1); % make results reproducible

kcl_A_values = mean_kcl_A + SD_kcl_A * randn(N, 1);
Vr_values = mean_Vr + SD_Vr * randn(N, 1);

% Apply the lower limit of 10% baseline
kcl_A_values = max(kcl_A_values, 0.10 * mean_kcl_A);

