%% Question 4: Population Pharmacodynamics (PopPD)
clc;
clear;
close all;

%% Model variables
% Index array
n.VEGF_b = 1;
n.VEGFR2_b = 2;
n.VEGFVEGFR2_b = 3;
n.Ab_b = 4;
n.VEGFAb_b = 5;
n.VEGF_t = 6;
n.VEGFR2_t = 7;
n.VEGFVEGFR2_t = 8;
n.Ab_t = 9;
n.VEGFAb_t = 10;
n.VEGF_r = 11;
n.VEGFR2_r = 12;
n.VEGFVEGFR2_r = 13;
n.Ab_r = 14;
n.VEGFAb_r = 15;

% Compartment volumes
p.Vol_b = 5*.6; % 5 litres, 60% available
p.Vol_t = 1*.611; % 1 litre, 61% available
p.Vol_r = 40*.0816; % 40 litres, 8% available

% Clearance and internalization
p.kcl_V  = 0.0648; % min-1
p.kcl_VA = 2.2e-5;
p.kcl_A  = 2.2e-5;

p.kintR2  = 0.0168; %min-1
p.kintVR2 = 0.0168;

% Production
p.VEGFprod_b = 0;
p.VEGFprod_t = 3;
p.VEGFprod_r = 10;

p.VEGFR2prod_b = 0;
p.VEGFR2prod_t = 2.85e2*p.kintR2; % p.VEGFR2prod_t = goal conc * p.kintR2
p.VEGFR2prod_r = 2.2e3*p.kintR2; % p.VEGFR2prod_n = goal conc * p.kintR2

% Binding
p.konVR  = 6e-4; % pM-1 min-1
p.koffVR = 0.06; % min-1

p.konVA  = 5.52e-6; % pM-1 min-1
p.koffVA = 0.012;    % min-1

% Compartmental transport
p.k_bt = 4.12e-4; % min-1
p.k_br = 3.19e-3; % min-1
p.k_tb = 4.12e-4; % min-1
p.k_rb = 3.19e-3+6.15e-4; % min-1; additional effect of lymphatic transport

p.AbEx = 1;

% Antibody dose
dose = 10*70/150000000*1e12; % 10mg/kg * person size = 70 kg => 700 mg; MW = 150 kDa = 150,000,000 mg/mol

% Initial conditions
y0 = zeros(15,1);
sstime = 60*24*10;
endtime = 60*24*21;

% Solver settings
options = odeset('MaxStep',5e-2, 'AbsTol', 1e-5,'RelTol', 1e-5,'InitialStep', 1e-2);

%% Load the 100 patients from the csv file
% Corrected csv from the instructor (VirtualPatientsTask4_corr.csv):
% both columns are already production rates in pM/min
% Column 1 = patient number
% Column 2 = sVEGF,tumor   -> tumor VEGF production rate (pM/min); baseline = 3
% Column 3 = sVEGFR2,tumor -> tumor VEGFR2 production rate (pM/min); baseline = 2.85e2*kintR2 = 4.79
%   (the original csv listed sVEGFR2 in pM; the corrected values = old values * kintR2)
patientData = readmatrix('VirtualPatientsTask4_corr.csv');

patient_ID = patientData(:, 1);
sVEGF_t_values = patientData(:, 2);   % pM/min
sVEGFR2_t_values = patientData(:, 3); % pM/min
N = length(patient_ID);

% Set to false to skip the 100 simulations and load the saved results instead
runSimulation = false;

%% Set simulation time and storage
t_post = (0:60:endtime)';
t_days = t_post / (60 * 24);

% Store results:
% 1st dimension = time
% 2nd dimension = molecule / state
% 3rd dimension = patient
Yall = zeros(length(t_post), 15, N);

%% Simulate each patient
if runSimulation
    for i = 1:N
        % Start with the original model parameters
        p_patient = p;

        % Assign the patient-specific tumor expression levels
        p_patient.VEGFprod_t = sVEGF_t_values(i);
        p_patient.VEGFR2prod_t = sVEGFR2_t_values(i);

        % Calculate steady state before antibody dosing
        % (different production rates -> different pre-treatment steady state)
        p_patient.AbEx = 1;

        [~, Yss] = ode45( ...
            @(t,y) VEGFAbeqns(t, y, p_patient, n), ...
            [0 sstime], y0, options);

        % Take the final steady-state concentrations
        y0_patient = Yss(end, :)';

        % Keep antibody transport enabled after dosing
        p_patient.AbEx = 1;

        % Give the original antibody dose in blood
        y0_patient(n.Ab_b) = y0_patient(n.Ab_b) + dose / p_patient.Vol_b;

        % Simulate 21 days after antibody administered
        [~, Ypatient] = ode45( ...
            @(t, y) VEGFAbeqns(t, y, p_patient, n), ...
            t_post, y0_patient, options);

        % Save results
        Yall(:, :, i) = Ypatient;
        fprintf('Patient %d of %d completed\n', i, N);

    end

    % Save the complete dataset
    save('Q4_VirtualPatients.mat', 'Yall', 't_post', 't_days', 'patient_ID', 'sVEGF_t_values', 'sVEGFR2_t_values', 'N');
end

% Load completed dataset
load('Q4_VirtualPatients.mat');

%% Plot concentrations
% Row = molecules
% Columns = blood, tumor, body

molecule_indices = [
    n.VEGF_b, n.VEGF_t, n.VEGF_r;
    n.VEGFR2_b, n.VEGFR2_t, n.VEGFR2_r;
    n.Ab_b, n.Ab_t, n.Ab_r;
    n.VEGFAb_b, n.VEGFAb_t, n.VEGFAb_r;
    n.VEGFVEGFR2_b, n.VEGFVEGFR2_t, n.VEGFVEGFR2_r;
    ];

molecule_names = {'Free VEGF' 'VEGFR2' 'Antibody' 'VEGF-antibody complex' 'VEGF-VEGFR2 complex'};

compartment_names = {'Blood' 'Tumor' 'Rest of body'};

fig = figure('Name', 'Task 4 PopPD', 'Color', 'w');

for m = 1:5

    for c = 1:3
        subplot(5, 3, (m-1) * 3 + c);

        % Concentrations
        patient_data = squeeze(Yall(:, molecule_indices(m, c), :));

        % Percentiles
        percentiles = prctile(patient_data, [10 50 90], 2);

        lower = percentiles(:, 1);
        median_value = percentiles(:, 2);
        upper = percentiles(:, 3);

        % Plot the 10th to 90th percentile range
        fill([t_days; flipud(t_days)], ...
            [lower; flipud(upper)], ...
            [0.8 0.8 0.8], ...
            'EdgeColor', 'none');

        hold on;

        % Plot median
        plot(t_days, median_value, 'k', 'LineWidth', 1.8);

        title([molecule_names{m} '-' compartment_names{c}], 'FontSize', 10);
        xlabel('Time After Antibody Dose (days)')
        ylabel('Concentration (pM)');
        xlim([0, 21]);
        grid on;
        box on;

        % Pre-treatment free VEGF in the tumor spans ~2 orders of magnitude
        % between patients, so use a log axis for this panel
        if m == 1 && c == 2
            set(gca, 'YScale', 'log');
            set(gca, 'YMinorGrid', 'off');
        end

        % Show legend once
        if m == 1 && c == 1
            legend('10th-90th percentile', 'Median', 'Location', 'best');
        end

    end
end

set(fig, 'Position', [100 100 1600 1700]);
sgtitle('Population Pharmacodynamics: 100 Patients (Tumor VEGF/VEGFR2 Expression)');

% Save figure
exportgraphics(fig, 'Task4_PopPD.png', 'Resolution', 300);
savefig(fig, 'Task4_PopPD.fig');

%% Display summary
% Free VEGF in tumor before dosing (t = 0) and its lowest value after dosing
VEGF_t_all = squeeze(Yall(:, n.VEGF_t, :));
VEGF_t_baseline = VEGF_t_all(1, :)';
VEGF_t_min = min(VEGF_t_all, [], 1)';
VEGF_t_reduction = 100 * (1 - VEGF_t_min ./ VEGF_t_baseline);

fprintf('\nPatient Expression Summary:\n');

fprintf('Baseline VEGF production (tumor): 3 pM/min\n');
fprintf('Sample mean VEGF production (tumor): %.4f pM/min (range %.4f - %.4f)\n', ...
    mean(sVEGF_t_values), min(sVEGF_t_values), max(sVEGF_t_values));

fprintf('Baseline VEGFR2 production (tumor): %.4f pM/min\n', p.VEGFR2prod_t);
fprintf('Sample mean VEGFR2 production (tumor): %.4f pM/min (range %.4f - %.4f)\n', ...
    mean(sVEGFR2_t_values), min(sVEGFR2_t_values), max(sVEGFR2_t_values));

fprintf('\nPre-treatment free VEGF in tumor: median %.3f pM (range %.3f - %.3f)\n', ...
    median(VEGF_t_baseline), min(VEGF_t_baseline), max(VEGF_t_baseline));
fprintf('Maximum reduction of free VEGF in tumor: median %.1f%% (range %.1f%% - %.1f%%)\n', ...
    median(VEGF_t_reduction), min(VEGF_t_reduction), max(VEGF_t_reduction));

fprintf('\nAll %d patients simulated.\n', N);
