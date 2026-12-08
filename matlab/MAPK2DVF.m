%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Vector Field Analysis of the Reduced One-Dimensional PdP Model
%
% This MATLAB script generates the vector field (dAPP/dt vs APP) plots for
% the reduced one-dimensional phosphorylation--dephosphorylation (PdP)
% model. By selecting the desired kinetic parameter set and ATOT values,
% the script computes steady states and overlays the corresponding vector
% field curves together with equilibrium points.
%
% This code was used to generate the vector field plots presented in:
%   • Figure 3 (Panels C and D)
%   • Figure 4 (Panels C and D)
%   • Figure 5 (Panels C and D)
%   • Figure 6 (Panels E and F)
%
% Development Environment
% -----------------------
% MATLAB : R2024b Update 6 (Version 24.2.0.2923080)
% Java   : OpenJDK 64-Bit Server VM 11.0.27+6-LTS (Amazon.com Inc.)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear
close all
clc
syms A APP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% Parmaeters for PF + TC bifurcations [TB: 77-82] %%%%%%%
% ATOT_vals = [60.10182(LP) 75 84.842105(BP)];     For TB + SN
% ATOT_vals = [60.962713(LP1) 58.5 56.455033(LP2)];    For SN
% ATOT_vals = [133.68421(PF1)];                     For PF km5=51.5
% ATOT_vals = [120.9356(LP) 121.57895(BP)];         For PF/SN km5= 40
% ATOT_vals = [168.24551(LP)    174.21053 (BP)];         For PF/SN km5= 90
%ATOT_vals = 75; %%% For TB +SN (Frame-1)
ATOT_vals=58; %%% For SN (Frame-2)
% ATOT_vals = 150; %%% For PF (Frame-3)
%ATOT_vals = 56;
%ATOT_vals = 63;
%ATOT_vals = 50;
%ATOT_vals = 100;
%ATOT_vals = 125;
KTOT=100;PTOT=100;
km1=50.5; km3=500; km7=500;k2=0.01;
k6=0.01; k8=0.2;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
frame=1;             %%%%%%%% Change the frame     %%%%%%%%%%
% k4=0.2; km5=5.1;    %%%%%%%% for SN + TC frame-1  %%%%%%%%%%
 k4=0.21; km5=5.1;   %%%%%%%% for SN      frame-2  %%%%%%%%%%
%  k4=0.2; km5=51.5;     %%%%%%%% for PF     frame-3   %%%%%%%%%%
%k4=0.2; km5=40;     %%%%%%%% for PF     frame-3   %%%%%%%%%%
%k4=0.2; km5=90;     %%%%%%%% for PF     frame-3   %%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%% CHOOSE THE SET OF ATOT VALUES  %%%%%%%%%%%%%

% ATOT_vals = [60.10182 75 84.842105];        %%% 
% ATOT_vals = [60.962713 58.5 56.455033];   %%% 
% ATOT_vals = 60;                            %%% single curve

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
plot_colors = {[0.5 0 0.5],[0.85 0 0],[0.1 0.6 0.1],[0.9 0.6 0],[0.6 0.4 0]};

figure; hold on
MPP1 = 0:1:100;

for ii = 1:length(ATOT_vals)
    ATOT = ATOT_vals(ii);

    %%%%%%%% Write AP in terms of A and APP using conservation relationship.
    %%%%%%%%%%% Step-1: Write AP in terms of A and APP
    v1 = (k2*KTOT*A/km1)./(1 + (ATOT-A-APP)/km3 + A/km1);
    v3 = (k8*PTOT*(ATOT-A-APP)/km7)./(1 + APP/km5  + (ATOT-A-APP)/km7);
    %%%%%%%%%% Step-2 and 3: Solve for A %%%%%%%%%%%%%%%%%%%%%%
    MSOL = vpasolve(v3-v1==0,A);
    %%%%%%%%% Step-3: write v2 and v3 in terms of APP
    v2 = (k4*KTOT*(ATOT-MSOL-APP)/km3)./(1 + MSOL/km1 + (ATOT-MSOL-APP)/km3);
    v4 = (k6*PTOT*APP/km5) ./(1 + (ATOT-MSOL-APP)/km7+ APP/km5);
    %%%%%%%%%%%%%%%%%% Step-4: Solving for APP to get steady states
    v22 = v2(2);
    v32 = v4(2);
    RATEAPP = v22-v32;

    j1 = 1;
    sol4 = [];
    for jx = 0:1:100
        sol2 = vpasolve(RATEAPP,APP,[jx jx+1]);
        if isempty(sol2) ~= 1
            sol3 = unique(sol2);
            sol4(j1) = sol3(1);
            j1 = j1+1;
        end
    end
    sol1 = sol4';

    col = plot_colors{mod(ii-1,length(plot_colors))+1};

    %%%%%%% Vector field curve for this ATOT %%%%%%%%%%%%%%%%%%%%%
    MX = double(subs(RATEAPP,MPP1));
    plot(MPP1,MX,'Color',col,'LineWidth',2)

    %%%%%%% Zero-crossing (steady-state) markers for this ATOT %%%%
    plot(sol1,zeros(size(sol1)),'o','MarkerSize',10, ...
        'MarkerFaceColor',col,'MarkerEdgeColor','k','LineWidth',1)
end

z1 = zeros(size(MPP1));
plot(MPP1,z1,'k','LineWidth',2)

xlabel('\it APP','fontweight','bold','fontsize',20)
ylabel('\it dAPP/dt','fontweight','bold','fontsize',20)
ax = gca;
ax.XAxis.LineWidth = 3;
ax.XAxis.Color = 'k';
ax.YAxis.LineWidth = 3;
ax.YAxis.Color = 'k';
ax.FontSize = 10;
ax.FontWeight = 'bold';
grid on
title('1D MODEL','fontsize',15)
axis([0 40 -0.2 0.2])