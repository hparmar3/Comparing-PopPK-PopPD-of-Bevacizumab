%% Question 3: Population Pharmokinetics (PopPK)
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
% parameters - production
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

%% Generate 100 virtual patients or reload the dataset
N = 100;

% Baseline means from the original model
mean_kcl_A = p.kcl_A;
mean_Vr = p.Vol_r;

% Standard deviations
SD_kcl_A = 0.45 * mean_kcl_A;
SD_Vr = 0.30 * mean_Vr;

% Generate normally distributed patient parameters
rng(1); % make results reproducible

kcl_A_values = mean_kcl_A + SD_kcl_A * randn(N, 1);
Vr_values = mean_Vr + SD_Vr * randn(N, 1);

% Apply the lower limit of 10% baseline
kcl_A_values = max(kcl_A_values, 0.10 * mean_kcl_A);
Vr_values = max(Vr_values, 0.10 * mean_Vr);

%% Set simulation time and storage
t_post = (0:60:endtime)';
t_days = t_post / (60 * 24);

% Store results:
% 1st dimension = time
% 2nd dimension = molecule / state
% 3rd dimension = patient
Yall = zeros(length(t_post), 15, N);

%% Simulate each virtual patient
for i = 1:N
    % Start with the original model parameters
    p_patient = p;

    % Assign sample parameters
    p_patient.kcl_A = kcl_A_values(i);
    p_patient.kcl_VA = kcl_A_values(i);
    p_patient.Vol_r = Vr_values(i);

    % Calculate steady state before antibody dosing
    p_patient.AbEx = 1;

    [~, Yss] = ode45( ...
        @(t,y) VEGFAbeqns(t, y, p_patient, n), ...
        [0 sstime], y0, options);

    % Take the final steady-state concentrations
    y0_patient = Yss(end, :)';

    % Disable antibody transport
    %p_patient.AbEx = 0;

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
save('Q3_VirtualPatients.mat', 'Yall', 't_post', 't_days', 'kcl_A_values', 'Vr_values', 'N', 'mean_kcl_A', 'mean_Vr');

% Load completed dataset
load('Q3_VirtualPatients.mat');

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

molecule_names = {'Free VEGF' 'VEGFR2' 'Antibody' 'VEGF-antibody complex'};

compartment_names = {'Blood' 'Tumor' 'Rest of body'};

fig = figure('Name', 'Task 3 PopPK', 'Color', 'w');

for m = 1:4
    %figure;

    for c = 1:3
        %subplot(3, 1, c);
        subplot(4, 3, (m-1) * 3 + c);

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
        %legend('10th-90th percentile', 'Median');
        %ylim([0, 1]);
        %xlim([0, 21]);
        grid on;
        box on;

        % Show legend once
        if m == 1 && c == 1
            legend('10th-90th percentile', 'Median', 'Location', 'best');
        end

    end
end

set(fig, 'Position', [100 100 1600 1400]);
sgtitle('Population Pharmacokinetics: 100 Virtual Patients');

% Save figure
exportgraphics(fig, 'Task3_PopPK.png', 'Resolution', 300);
savefig(fig, 'Task3_PopPK.fig');

%% Display parameter summary
fprintf('\nVirtual Patient Parameter Summary:\n');

fprintf('Baseline kcl_A: %.6g min^-1\n', mean_kcl_A);
fprintf('Sample mean kcl_A: %6g min^-1\n', mean(kcl_A_values));

fprintf('Baseline Vr: %.6f L\n', mean_Vr);
fprintf('Sample mean Vr: %6f L\n', mean(Vr_values));

fprintf('\nAll 100 virtual patients simulated.\n');