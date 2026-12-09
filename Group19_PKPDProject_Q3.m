%% Question 3: Population Pharmokinetics (PopPK)
clc;
clear;
close all;

% Number of virtual patients
N = 100;

% Baseline parameter value
kcl_A_mean = 2.2e-5; % min^-1
Vr_mean = 3.26; % L

% Coefficients of variation
CV_kcl_A = 0.45;
CV_Vr = 0.30;

% Calculate standard deviations
kcl_A_SD = kcl_A_mean * CV_kcl_A;
Vr_SD = Vr_mean * CV_Vr;

% Generate random parameter value
rng(1);

kcl_A = kcl_A_mean + kcl_A_SD * randn(N, 1);
Vr = Vr_mean + Vr_SD * randn(N, 1);

% Apply lower limits (10% of baseline)
kcl_A = max(kcl_A, 0.1 * kcl_A_mean);
Vr = max(Vr, 0.1 * Vr_mean);

% VEGF-antibody complex has the same clearance rate constant as the
% antibody
kcl_VA = kcl_A;

% Display generated patient parameters
patients = table((1:N)', kcl_A, kcl_VA, Vr, ...
    'VariableNames', {'Patient', 'kcl_A', 'kcl_VA', 'Vr'});

disp(patients);