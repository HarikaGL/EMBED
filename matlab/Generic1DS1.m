%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generic 1D Models for Codimension-2 Bifurcations
%
% This MATLAB code uses the generic one-dimensional (1D) model
% to illustrate Saddle-Node–Transcritical (SNTC) and
% Saddle-Node–Pitchfork (SNPF) bifurcations. By selecting the desired
% equation in the USER INPUT section, the script computes equilibrium
% branches, determines their stability, and generates the corresponding
% bifurcation diagrams and vector field plots.
%
% This code was used to generate Supplementary Figure S1 of the manuscript.
%
% Development Environment
% -----------------------
% MATLAB : R2024b Update 6 (Version 24.2.0.2923080)
% Java   : OpenJDK 64-Bit Server VM 11.0.27+6-LTS (Amazon.com Inc.)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;

%% =====================================
%% USER INPUT (ONLY EDIT THIS)
%% =====================================

syms x s
f_sym = s*x + x^2 - x^3;   % SNTC (LP > BP)
%f_sym = s*x - x^2 - x^3;   % SNTC (LP < BP)
%f_sym = s*x - x^3 + x^5;   % SNPF

s_range = linspace(-0.5,0.5,400);
s_samples = [-0.5 -0.25 0 0.25];   % for vector field

%% =====================================
%% Convert to function
%% =====================================

f = matlabFunction(f_sym,'Vars',[x s]);
dfdx_sym = diff(f_sym,x);
dfdx = matlabFunction(dfdx_sym,'Vars',[x s]);

%% =====================================
%% FIGURE 1: Bifurcation Diagram
%% =====================================

figure(1); hold on;

for i = 1:length(s_range)

    s_val = s_range(i);

    sol = vpasolve(subs(f_sym,s,s_val)==0,x);
    r = double(sol);
    r = r(abs(imag(r))<1e-6);
    r = real(r);

    for j = 1:length(r)

        stability = dfdx(r(j),s_val);

        if stability < 0
            plot(s_val,r(j),'r.','MarkerSize',12) % stable
        elseif stability > 0
            plot(s_val,r(j),'k.','MarkerSize',12) % unstable
        else
            plot(s_val,r(j),'mo','MarkerSize',8,'LineWidth',2) % bifurcation
        end

    end
end

xlabel('s')
ylabel('x^*')
title('Bifurcation Diagram')
grid on
box on

%% =====================================
%% FIGURE 2: Vector Field / Phase Plots
%% =====================================

figure(2); hold on;

x_vals = linspace(-2,2,1000);

colors = lines(length(s_samples));

for i = 1:length(s_samples)

    s_val = s_samples(i);
    dxdt = f(x_vals,s_val);

    plot(x_vals,dxdt,'LineWidth',2,'Color',colors(i,:))
end

yline(0,'k--','LineWidth',1.5)

%% Mark steady states

for i = 1:length(s_samples)

    s_val = s_samples(i);

    sol = vpasolve(subs(f_sym,s,s_val)==0,x);
    r = double(sol);
    r = r(abs(imag(r))<1e-6);
    r = real(r);

    for j = 1:length(r)

        stability = dfdx(r(j),s_val);

        if stability < 0
            plot(r(j),0,'ro','MarkerFaceColor','r','MarkerSize',6)
        else
            plot(r(j),0,'ko','MarkerFaceColor','k','MarkerSize',6)
        end

    end
end

xlabel('x')
ylabel('dx/dt')
title('Vector Field / Phase Plot')
legend(arrayfun(@(s) sprintf('s = %.2f',s),s_samples,'UniformOutput',false))
grid on
box on