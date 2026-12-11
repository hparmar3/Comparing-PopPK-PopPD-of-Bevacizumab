% Task 1 
clear all;
close all;

% Driver: Simplified model for Stefanini et al
% one isoform of VEGF; one receptor; one antibody
% three tissues (blood (central), tumor, rest of body)
% 2025-11-18
% index array (for readability of equations)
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

% parameters - compartment volumes (specifically, interstitial space)
p.Vol_b = 5*.6; % 5 litres, 60% available
p.Vol_t = 1*.611; % 1 litre, 61% available
p.Vol_r = 40*.0816; % 40 litres, 8% available

% parameters - clearance and internalization
p.kcl_V  = 0.0648; % min-1
p.kcl_VA = 2.2e-5;
p.kcl_A  = 2.2e-5;

p.kintR2  = 0.0168; %min-1
p.kintVR2 = 0.0168;

% parameters - production
p.VEGFprod_b = 0;
p.VEGFprod_t = 3; 
p.VEGFprod_r = 10; 

p.VEGFR2prod_b = 0; 
p.VEGFR2prod_t = 2.85e2*p.kintR2; % p.VEGFR2prod_t = goal conc * p.kintR2
p.VEGFR2prod_r = 2.2e3*p.kintR2; % p.VEGFR2prod_n = goal conc * p.kintR2

% parameters - binding
p.konVR  = 6e-4; % pM-1 min-1 
p.koffVR = 0.06; % min-1

p.konVA  = 5.52e-6; % pM-1 min-1
p.koffVA = 0.012;    % min-1

% compartmental transport
p.k_bt = 4.12e-4; % min-1
p.k_br = 3.19e-3; % min-1
p.k_tb = 4.12e-4; % min-1
p.k_rb = 3.19e-3+6.15e-4; % min-1; additional effect of lymphatic transport
p.AbEx = 1; % set to 0 for no antibody transport; set to 1 for regular transport

% antibody dose
dose = 10*70/150000000*1e12; % 10mg/kg * person size = 70 kg => 700 mg; MW = 150 kDa = 150,000,000 mg/mol

% simulations - 1 - run to steady state, no antibody (observe levels of
% VEGF in each tissue)

% initial conditions 
y0 = zeros(15,1);
sstime = 60*24*10;
options = odeset('MaxStep',5e-2, 'AbsTol', 1e-5,'RelTol', 1e-5,'InitialStep', 1e-2);
[T1,Y1] = ode45(@VEGFAbeqns,[0:1:sstime],y0,options,p,n);
y0ss = Y1(end,:)';

p.AbEx = 1; % set to 0 for no antibody transport; set to 1 for regular transport

y0ss(n.Ab_b)=y0ss(n.Ab_b)+dose/p.Vol_b; % add antibody dose
endtime = 60*24*21; 

f1 = figure('Units','centimeters','Position',[1 1 20 23],'Color','w');
columnTitles = {'A. No antibody extravasation', 'B. With antibody extravasation'};
for abex = [0 1]
    p.AbEx = abex; % set to 0 for figure A first; then set to 1 for figure B
    [T2,Y2] = ode45(@VEGFAbeqns,[sstime:1:(sstime+endtime)],y0ss,options,p,n);
    Tout = [T1;T2]-sstime; % normalize to antibody addition at time zero
    Yout = [Y1;Y2];
    
    %% VISUALIZATION
    
    % figure('visible',on); % only show figures if flag is 'on'
    % convert minutes to days
    T_day = (T2-sstime)/1440;
    
    % reproduce figure 1A, 1B
    ax1a = subplot(3,2,1+abex);
    hold on;
    plot(ax1a, T_day,Y2(:,n.VEGF_b),'k--','linewidth',3)
    plot(ax1a, T_day,Y2(:,n.VEGF_t),'k:','linewidth',3)
    plot(ax1a, T_day,Y2(:,n.VEGF_r),'k-','linewidth',3)
    title(ax1a, columnTitles{abex + 1})
    ylabel('free [VEGF] (pM)')
    xlabel('time (days)')
    xlim([0,21])
    hold off;
    
    if abex == 0
        % Add a zoomed view of the blood curve inside Figure 1A
        pos = ax1a.Position;   % [left bottom width height] of the top-left panel
        insetPos = [pos(1) + 0.45*pos(3), pos(2) + 0.26*pos(4), 0.48*pos(3), 0.34*pos(4)];
        axZoom = axes('Parent', f1, 'Units', 'normalized', 'Position', insetPos);
        plot(axZoom, T_day, Y2(:,n.VEGF_b), 'k--', 'LineWidth', 1.5)
        xlim(axZoom, [0 21])
        ylim(axZoom, [0 5])
        title(axZoom, 'Blood')
        xlabel(axZoom, 'Days')
        ylabel(axZoom, 'Free VEGF (pM)')
        box(axZoom, 'on')
    end

    if abex == 1
        legend(ax1a, 'Blood', 'Tumor', 'Normal tissue', 'Location', 'northeast');
    end
    
    % reproduce figure S1A, S1B
    ax2a = subplot(3,2,abex+3);
    hold on;
    plot(ax2a, T_day,Y2(:,n.Ab_b),'k--','linewidth',3)
    plot(ax2a, T_day,Y2(:,n.Ab_t),'k:','linewidth',3)
    plot(ax2a, T_day,Y2(:,n.Ab_r),'k-','linewidth',3)
    ylabel('Free bevacizumab (pM)')
    xlabel('time (days)')
    xlim([0,21])
    hold off;

    % reproduce figure S2A, S2B
    ax3a = subplot(3,2,abex+5);
    hold on;
    plot(ax3a,T_day,Y2(:,n.VEGFAb_b),'k--','linewidth',3)
    plot(ax3a,T_day,Y2(:,n.VEGFAb_t),'k:','linewidth',3)
    plot(ax3a,T_day,Y2(:,n.VEGFAb_r),'k-','linewidth',3)
    ylabel('VEGF–bevacizumab complex (pM)')
    xlabel('time (days)')
    xlim([0,21])
    hold off;
end
sgtitle(f1, 'Task 1: Single 10 mg/kg bevacizumab dose')
exportgraphics(f1, 'Task1_single_dose.pdf', 'ContentType', 'vector');