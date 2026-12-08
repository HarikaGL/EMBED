%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EMBED: Ensemble-Based Bifurcation Exploration and Design
%
% This MATLAB file contains the EMBED framework developed for
% automated ensemble bifurcation analysis of the dual
% phosphorylation--dephosphorylation (PdP) model.
%
% The script contains all parameter configurations used to generate the
% results presented in Figures 7--11 of the manuscript, including:
%
%   • Figure 7  : Pitchfork (PF) and Saddle-Node–Transcritical (SNTC)
%                 bifurcation analyses.
%   • Figure 8  : S-shaped Saddle-Node (S-SN) bifurcation analyses.
%   • Figure 9  : Z-shaped Saddle-Node (Z-SN) bifurcation analyses.
%   • Figure 10 : Ensemble exploration using progressively expanded
%                 parameter ranges.
%   • Figure 11 : Experimentally guided parameter sampling, including
%                 Wide-range, S-enriched, Z-enriched, and PF/SNTC-enriched
%                 ensemble analyses.
%
% The script performs:
%   1. Latin Hypercube Sampling (LHS) of kinetic parameters.
%   2. Automatic steady-state computation.
%   3. Numerical continuation using MatCont.
%   4. Detection of LP and BP singularities.
%   5. Automatic classification of dynamical regimes.
%   6. Export of figures, parameter sets, and summary statistics.
%
% Software Requirements
% ---------------------
% • MATCONT :
% • This script should be placed inside the MATCONT installation
%   directory (or executed with MATCONT as the active working directory)
%   so that all required continuation functions are accessible.
%
% Development Environment
% -----------------------
% MATLAB Version : R2024b Update 6
%                  (Version 24.2.0.2923080)
%
% Java Version   : Java 1.8.0_202-b08
%                  Oracle Corporation Java HotSpot(TM) 64-Bit Server VM
%                  (mixed mode)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;
 
%% Create output directory with timestamp
%timestamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
%output_dir = fullfile(pwd, ['bifurcation_analysis_' timestamp]);
init

%timestamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
output_dir = fullfile(pwd, 'check');


mkdir(output_dir);
fprintf('Output directory created: %s\n', output_dir);

% Create subdirectories for different file types
figures_dir = fullfile(output_dir, 'figures');
mat_dir = fullfile(output_dir, 'mat_files');
mkdir(figures_dir);
mkdir(mat_dir);
fprintf('Subdirectories created for figures and mat files\n');

%% Base parameters chosen
param_names = {'ATOT','km5','k4','KTOT','PTOT','km1','km3','km7','k2','k6','k8'};
Param_Base_Vec =[0.1;50.5;0.2;100;100;50.5;500;500;0.01;0.02;0.2]';
numParams = length(Param_Base_Vec);

%% ===== BLOCK I: SPECIFIED PARAMETER BOUNDS =================

type=1;
%%   Case-I:  PF bifurcation
%% Figure 7 (I)
% bounds.KTOT = [100 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [51 55];
% bounds.km5 = [51 55];
% bounds.km3 = [500 500];
% bounds.km7 = [500 500];
% bounds.k2 = [0.01 0.01];
% bounds.k6 = [0.01 0.01];
% bounds.k4 = [2.1e-1 2.1e-1];
% bounds.k8 = [2.1e-1 2.1e-1];

%% Figure 7 (II)
% bounds.KTOT = [1 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [51 55];
% bounds.km5 = [51 55];
% bounds.km3 = [500 500];
% bounds.km7 = [5 500];
% bounds.k2 = [0.01 0.01];
% bounds.k6 = [0.01 1];
% bounds.k4 = [2.1e-1 2];
% bounds.k8 = [2e-1 2];

%% Figure 7 (III)
% bounds.KTOT = [100 100];
% bounds.PTOT = [1 100];
% bounds.km1 = [51 55];
% bounds.km5 = [51 55];
% bounds.km3 = [5 500];
% bounds.km7 = [500 500];
% bounds.k2 = [0.01 1];
% bounds.k6 = [0.01 0.01];
% bounds.k4 = [2.1e-1 2.1e-1];
% bounds.k8 = [2.1e-1 2.1e-1];

%% Figure 7 (IV)
% bounds.KTOT = [100 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [51 55];
% bounds.km5 = [5 100];
% bounds.km3 = [500 500];
% bounds.km7 = [500 500];
% bounds.k2 = [0.01 0.01];
% bounds.k6 = [0.01 0.01];
% bounds.k4 = [2.1e-1 2.1e-1];
% bounds.k8 = [2.1e-1 2.1e-1];

%% Figure 7 (V)
% bounds.KTOT = [100 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [5 55];
% bounds.km5 = [51 55];
% bounds.km3 = [500 500];
% bounds.km7 = [500 500];
% bounds.k2 = [0.01 0.01];
% bounds.k6 = [0.01 0.01];
% bounds.k4 = [2.1e-1 2.1e-1];
% bounds.k8 = [2.1e-1 2.1e-1];


%% Case II: SN 
%% Figure 8 (I)
% bounds.KTOT = [100 100]; 
% bounds.PTOT = [100 100];
% bounds.km1  = [51 100];
% bounds.km5 =  [5 10];
% bounds.km3 = [500 500];
% bounds.km7  =[500  500];
% bounds.k2  = [1e-2 1e-2];
% bounds.k6 =  [1e-2 1e-2];
% bounds.k4  = [2.1e-1 2.1e-1];
% bounds.k8  = [2e-1 2e-1];

%% Figure 8 (II)
% bounds.KTOT = [100 100]; 
% bounds.PTOT = [100 100];
% bounds.km1  = [51 100];
% bounds.km5 =  [5 100];
% bounds.km3 = [500 500];
% bounds.km7  =[5  500];
% bounds.k2  = [1e-2 1e-2];
% bounds.k6 =  [1e-2 1];
% bounds.k4  = [2.1e-1 2.1e-1];
% bounds.k8  = [2e-1 2];

%% Figure 8 (III)
% bounds.KTOT = [100 100]; 
% bounds.PTOT = [1 100];
% bounds.km1  = [51 100];
% bounds.km5 =  [5 10];
% bounds.km3 = [5 500];
% bounds.km7  =[500  500];
% bounds.k2  = [1e-2 1];
% bounds.k6 =  [1e-2 1e-2];
% bounds.k4  = [2.1e-1 2];
% bounds.k8  = [2e-1 2e-1];

% %% Figure 8 (IV)
% bounds.KTOT = [1 100]; 
% bounds.PTOT = [100 100];
% bounds.km1  = [51 100];
% bounds.km5 =  [5 10];
% bounds.km3 = [500 500];
% bounds.km7  =[500  500];
% bounds.k2  = [1e-2 1e-2];
% bounds.k6 =  [1e-2 1e-2];
% bounds.k4  = [2.1e-1 2.1e-1];
% bounds.k8  = [2e-1 2e-1];

%% Only Z-shaped dynamics
%% Figure 9 (I)
bounds.KTOT = [100 100];
bounds.PTOT = [100 100];
bounds.km1 = [5 10];
bounds.km5 = [100 500];
bounds.km3 = [500 500];
bounds.km7  =[500 500];
bounds.k2  = [0.01 0.01];   
bounds.k6 = [0.01 0.01];   
bounds.k4  = [1e-1  1e-1];
bounds.k8  = [1.1e-1 1.1e-1];

%% Figure 9 (II)
% bounds.KTOT = [100 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [5 10];
% bounds.km5 = [100 500];
% bounds.km3 = [500 500];
% bounds.km7  =[500 500];
% bounds.k2  = [0.01 0.01];   
% bounds.k6 = [0.01 1];   
% bounds.k4  = [1e-1  1e-1];
% bounds.k8  = [1.1e-1 1.1e-1];

%% Figure 9 (III)
% bounds.KTOT = [100 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [5 10];
% bounds.km5 = [100 500];
% bounds.km3 = [500 500];
% bounds.km7  =[500 500];
% bounds.k2  = [0.01 1];   
% bounds.k6 = [0.01 0.01];   
% bounds.k4  = [1e-1  1];
% bounds.k8  = [1.1e-1 1.1e-1];

%% Figure 9 (IV)
% bounds.KTOT = [1 100];
% bounds.PTOT = [100 100];
% bounds.km1 = [5 100];
% bounds.km5 = [100 500];
% bounds.km3 = [500 500];
% bounds.km7  =[5 500];
% bounds.k2  = [0.01 0.01];   
% bounds.k6 = [0.01 0.01];   
% bounds.k4  = [1e-1  1.1e-1];
% bounds.k8  = [1.1e-1 1.1e-1];

%% Figure 9 (V)
% bounds.KTOT = [100 100];
% bounds.PTOT = [1 100];
% bounds.km1 = [5 10];
% bounds.km5 = [100 500];
% bounds.km3 = [5 500];
% bounds.km7  =[500 500];
% bounds.k2  = [0.01 0.01];   
% bounds.k6 = [0.01 0.02];   
% bounds.k4  = [1e-1  1e-1];
% bounds.k8  = [1.1e-1 1.1e-1];

%% Figure 10 A and B
% bounds.KTOT = [1 100];
% bounds.PTOT = [1 100];
% bounds.km1 = [5 500];
% bounds.km5 = [5 100];
% bounds.km3 = [5  500];
% bounds.km7 = [5 500];
% bounds.k2 = [0.01 1];
% bounds.k6 = [0.01 1];
% bounds.k4 = [0.1 2];
% bounds.k8 = [0.11 2];

%% Figure 10 C and D
% bounds.KTOT = [1 500];
% bounds.PTOT = [1 500];
% bounds.km1 = [1 500];
% bounds.km5 = [1 500];
% bounds.km3 = [1  500];
% bounds.km7 = [1 500];
% bounds.k2 = [0.01 5];
% bounds.k6 = [0.01 5];
% bounds.k4 = [0.01 5];
% bounds.k8 = [0.01 5];


%% Literature
%% Figure 11 (A)
% bounds.KTOT = [100 1200];
% bounds.PTOT = [300 1000];
% bounds.km5 = [300 300]; % Exp
% bounds.k4 = [0.0357 0.0357];
% bounds.km1 = [300 300]; % Exp
% bounds.km3 = [46  46]; %
% bounds.km7 = [300 300];
% bounds.k2 = [0.0747 0.0747];
% bounds.k6 = [0.0585 0.0585];
% bounds.k8 = [0.0315 0.0315];

%% Figure 11 (B)
% bounds.KTOT = [100 1200];
% bounds.PTOT = [300 1000];
% bounds.km5 = [10 400]; % Exp
% bounds.k4 = [0.01 0.1];
% bounds.km1 = [10 400]; % Exp
% bounds.km3 = [10  400]; %
% bounds.km7 = [10 400];
% bounds.k2 = [0.01 0.1];
% bounds.k6 = [0.01 0.1];
% bounds.k8 = [0.01 0.1];

%% Figure 11 (C)
% bounds.KTOT = [400 500];
% bounds.PTOT = [600 700];
% bounds.km5 = [15 20]; % Exp
% bounds.k4 = [0.05 0.055];
% bounds.km1 = [350 400]; % Exp
% bounds.km3 = [350 400]; %
% bounds.km7 = [30 40];
% bounds.k2 = [0.06 0.08];
% bounds.k6 = [0.01 0.02];
% bounds.k8 = [0.03 0.06];

%% Figure 11 (D)
% bounds.KTOT = [300 400];
% bounds.PTOT = [600 700];
% bounds.km5 = [300 400]; % Exp
% bounds.k4 = [0.06 0.08];
% bounds.km1 = [10 20]; % Exp
% bounds.km3 = [10 20]; %
% bounds.km7 = [100 200];
% bounds.k2 = [0.03 0.06];
% bounds.k6 = [0.03 0.06];
% bounds.k8 = [0.045 0.05];

%% Figure 11 (E)
% type = 2; % To apply symmetry constraints 
% tot_list = {'km1'};
% bounds.KTOT = [300 1000];
% bounds.PTOT = [300 1000];
% bounds.km5 = [250 350]; % Exp
% bounds.k4 = [0.03 0.08];
% bounds.km1 = [250 350]; % Exp
% bounds.km3 = [46  46]; %
% bounds.km7 = [300 300];
% bounds.k2 = [0.03 0.08];
% bounds.k6 = [0.03 0.08];
% bounds.k8 = [0.03 0.08];

%%
vary_list = {'KTOT','PTOT','km5','k4','km1','km3','km7','k2','k6','k8'};
tot_list = {};
%%  BLOCK II: LHS PARAMETER SAMPLING (log-space, with symmetry constraints)
fprintf('Generating LHS Design...\n');
numSamples = 5;  % Small number for demo

%% Build log-space bounds from the existing linear "bounds" struct
% (bounds_log.<field> = log10(bounds.<field>) for every field you already defined,
%  e.g. bounds.KTOT, bounds.PTOT, bounds.km5, bounds.k4, bounds.km1, bounds.km3,
%  bounds.km7, bounds.k2, bounds.k6, bounds.k8)
bounds_fields = fieldnames(bounds);
for f = 1:length(bounds_fields)
    fname = bounds_fields{f};
    bounds_log.(fname) = log10(bounds.(fname));
end

% LHS design: uniform draws in [0,1], reused for log-space (and linear) sampling
lhsNorm = lhsdesign(numSamples, numParams, 'Criterion', 'maximin', 'Iterations', 10);

% Preallocate — the loop below fills these in per parameter
paramSamples     = zeros(numSamples, numParams);
paramSamples_log = zeros(numSamples, numParams);

if type == 1
    % Sample each parameter
    for p = 1:numParams
        param_name = param_names{p};

        if strcmp(param_name, 'ATOT')
            % ATOT is fixed at baseline (not sampled)
            paramSamples(:, p) = Param_Base_Vec(p);
            paramSamples_log(:, p) = log10(Param_Base_Vec(p));

        elseif ismember(param_name, vary_list)
            % Sample in log space
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);

            % Store log values
            paramSamples_log(:, p) = log_samples;

            % Convert to original space (guarantees positivity)
            paramSamples(:, p) = 10.^log_samples;

        else
            % Non-varying parameters use baseline values
            paramSamples(:, p) = Param_Base_Vec(p);
            paramSamples_log(:, p) = log10(Param_Base_Vec(p));
        end
    end

elseif type == 2
    % Sample each parameter
    for p = 1:numParams
        param_name = param_names{p};

        if strcmp(param_name, 'ATOT')
            % ATOT is fixed at baseline (not sampled)
            paramSamples(:, p) = Param_Base_Vec(p);
            paramSamples_log(:, p) = log10(Param_Base_Vec(p));

        elseif strcmp(param_name, 'KTOT')
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;
            % PTOT mirrors KTOT
            paramSamples_log(:, 5) = paramSamples_log(:, p);
            paramSamples(:, 5) = paramSamples(:, p);

        elseif strcmp(param_name, 'km5')
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;
            % km1 mirrors km5 (may be overwritten below via tot_list)
            paramSamples_log(:, 6) = paramSamples_log(:, p);
            paramSamples(:, 6) = paramSamples(:, p);

        elseif strcmp(param_name, 'k2')
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;
            % k6 mirrors k2
            paramSamples_log(:, 10) = paramSamples_log(:, p);
            paramSamples(:, 10) = paramSamples(:, p);

        elseif strcmp(param_name, 'km3')
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;
            % km7 mirrors km3
            paramSamples_log(:, 8) = paramSamples_log(:, p);
            paramSamples(:, 8) = paramSamples(:, p);

        elseif strcmp(param_name, 'k4')
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;
            % k8 mirrors k4
            paramSamples_log(:, 11) = paramSamples_log(:, p);
            paramSamples(:, 11) = paramSamples(:, p);

        elseif ismember(param_name, tot_list)
            % km1 sampled independently (overrides the km5-mirrored value above)
            log_lower = bounds_log.(param_name)(1);
            log_upper = bounds_log.(param_name)(2);
            log_samples = log_lower + lhsNorm(:, p) * (log_upper - log_lower);
            paramSamples_log(:, p) = log_samples;
            paramSamples(:, p) = 10.^log_samples;

        else
            % Already handled by a mirroring branch above (PTOT, km7, k6, k8) — no-op
            fprintf('done\n');
        end
    end
end

% Add base case as first sample
paramSamples     = [Param_Base_Vec; paramSamples];
paramSamples_log = [log10(Param_Base_Vec); paramSamples_log];
numSamples = size(paramSamples, 1);

fprintf('Generated %d parameter sets\n', numSamples);
%% Initialize storage
all_sample_results = cell(numSamples, 1);
plotData = cell(numSamples, 1);      % Main branch [ATOT, state2]
extendedData = cell(numSamples, 1);  % Extended branches from BP
LP_points = cell(numSamples, 1);     % LP points [ATOT, conc]
BP_points = cell(numSamples, 1);     % BP points [ATOT, conc]
category = cell(numSamples, 1);

%% BLOCK III: MAIN ANALYSIS LOOP
fprintf('\nRunning bifurcation analysis with BP extension...\n');
hls = feval(@MAPK2D);
options = odeset('RelTol', 1e-8);

for k = 1:numSamples
    fprintf('\n=== Sample %d/%d ===\n', k, numSamples);

    X0 = zeros(2,1);
    P0 = paramSamples(k,:);
    ap1 = 1;
    Pcell = num2cell(P0);

    % Get steady state
    try
        [t,y] = ode15s(hls{2}, [0 1500], X0, options, Pcell{:});
        IC = y(end,:)';
        fprintf('  ✓ Steady state found\n');
    catch
        category{k} = 'FAILED (ODE)';
        fprintf('  ✗ ODE failed\n');
        continue;
    end

    % Initialize continuation
    try
        [x0, v0] = init_EP_EP(@MAPK2D, IC, P0, ap1);
    catch
        category{k} = 'FAILED (init)';
        fprintf('  ✗ Continuation init failed\n');
        continue;
    end

    %% BLOCK IV: Setup continuation options
    opt = contset;
    opt = contset(opt, 'InitStepSize', 1);
    opt = contset(opt, 'MaxStepSize', 1e-2);
    opt = contset(opt, 'MinStepSize', 1e-3);
    opt = contset(opt, 'MaxNewtoniters', 10);
    opt = contset(opt, 'FunTolerance', 1e-7);
    opt = contset(opt, 'TestFunctions', 1);
    opt = contset(opt, 'Locators', [1 1 1]);
    opt = contset(opt, 'Singularities', 1);
    opt = contset(opt, 'MaxNumPoints', 10000);

    % Run forward continuation
    try
        [x, v, s] = cont(@equilibrium, x0, [], opt);

        % Store main branch
        plotData{k} = [x(end,:); x(2,:)]';
        fprintf('  ✓ Forward continuation completed (%d points)\n', size(x,2));

        % Detect singularities
        lp_count = 0;
        bp_count = 0;
        lp_pts = [];
        bp_pts = [];
        bp_indices = [];

        if ~isempty(s)
            for i = 1:length(s)
                label = strtrim(s(i).label);
                idx = s(i).index;

                if strcmp(label, 'LP')
                    lp_count = lp_count + 1;
                    lp_pts = [lp_pts; x(end,idx), x(2,idx)];
                    fprintf('    Found LP at ATOT=%.4f, Conc=%.4f\n', x(end,idx), x(2,idx));
                elseif strcmp(label, 'BP')
                    bp_count = bp_count + 1;
                    bp_pts = [bp_pts; x(end,idx), x(2,idx)];
                    bp_indices = [bp_indices, i];
                    fprintf('    Found BP at ATOT=%.4f, Conc=%.4f\n', x(end,idx), x(2,idx));
                end
            end
        end

        LP_points{k} = lp_pts;
        BP_points{k} = bp_pts;

        %% BLOCK V: ========== EXTEND FROM BP POINTS BOTH DIRECTIONS ==========
        ext_branches = {};

        if ~isempty(bp_indices)
            fprintf('  Extending from %d BP points...\n', length(bp_indices));

            for b = 1:length(bp_indices)
                bp_s_idx = bp_indices(b);
                bp_idx = s(bp_s_idx).index;

                % Get BP point data
                xBP = x(1:length(IC), bp_idx);
                param_temp = P0;
                param_temp(ap1) = x(end, bp_idx);

                try
                    % Initialize from BP
                    [xx, vx] = init_BP_EP(@MAPK2D, xBP, param_temp, s(bp_s_idx), 1e-8);

                    % BACKWARD EXTENSION
                    opt_back = contset(opt, 'Backward', 1);
                   opt_back = contset(opt_back, 'MaxNumPoints', 5000);


                    [x_back, ~, s_back] = cont(@equilibrium, xx, vx, opt_back);

                    if ~isempty(x_back)
                        ext_branches{end+1} = struct(...
                            'data', [x_back(end,:); x_back(2,:)]', ...
                            'direction', 'backward', ...
                            'from_BP', bp_pts(b,:));

                        % Check for LP on backward branch
                        if ~isempty(s_back)
                            for i = 1:length(s_back)
                                if strcmp(strtrim(s_back(i).label), 'LP')
                                    idx_lp = s_back(i).index;
                                    new_lp = [x_back(end,idx_lp), x_back(2,idx_lp)];
                                    LP_points{k} = [LP_points{k}; new_lp];
                                    fprintf('    Found LP on backward branch: ATOT=%.4f, Conc=%.4f\n', ...
                                            new_lp(1), new_lp(2));
                                end
                            end
                        end
                    end

                    % FORWARD EXTENSION
                    opt_forward = contset(opt, 'Backward', 0);
                    opt_forward = contset(opt_forward, 'MaxNumPoints', 5000);
                    [x_forward, ~, s_forward] = cont(@equilibrium, xx, vx, opt_forward);

                    if ~isempty(x_forward)
                        ext_branches{end+1} = struct(...
                            'data', [x_forward(end,:); x_forward(2,:)]', ...
                            'direction', 'forward', ...
                            'from_BP', bp_pts(b,:));

                        % Check for LP on forward branch
                        if ~isempty(s_forward)
                            for i = 1:length(s_forward)
                                if strcmp(strtrim(s_forward(i).label), 'LP')
                                    idx_lp = s_forward(i).index;
                                    new_lp = [x_forward(end,idx_lp), x_forward(2,idx_lp)];
                                    LP_points{k} = [LP_points{k}; new_lp];
                                    fprintf('    Found LP on forward branch: ATOT=%.4f, Conc=%.4f\n', ...
                                            new_lp(1), new_lp(2));
                                end
                            end
                        end
                    end

                catch ME
                    fprintf('    Warning: BP extension failed: %s\n', ME.message);
                end
            end
        end

        extendedData{k} = ext_branches;

        % Update LP count
        lp_count = size(LP_points{k}, 1);

        % Classify
        if lp_count > 0 && bp_count > 0
            category{k} = 'LP+BP';
        elseif lp_count > 0
            category{k} = 'LP only';
        elseif bp_count > 0
            category{k} = 'BP only';
        else
            category{k} = 'No singularities';
        end

        % Store results
        all_sample_results{k} = struct(...
            'lp_count', lp_count, ...
            'bp_count', bp_count, ...
            'parameters', P0, ...
            'category', category{k});

        fprintf('  → Category: %s (LP=%d, BP=%d)\n', category{k}, lp_count, bp_count);

    catch ME
        category{k} = 'FAILED (cont)';
        fprintf('  ✗ Continuation failed: %s\n', ME.message);
    end
end

%% PLOT 1: Bifurcation curves with extended branches
%% BLOCK VI: PLOT 1: Bifurcation curves with extended branches (LHS samples only)
%figure('Position', [100, 100, 1400, 800]);
figure(1)
% Get unique categories, excluding failed ones
all_cats = unique(category);
all_cats = all_cats(~strcmp(all_cats, 'FAILED (ODE)') & ~strcmp(all_cats, 'FAILED (init)') & ...
                     ~strcmp(all_cats, 'FAILED (cont)'));

% Filter to only include categories that have LHS samples (k>=2)
cats_with_samples = {};
for i = 1:length(all_cats)
    has_samples = false;
    for k = 2:numSamples  % Check LHS samples only
        if strcmp(category{k}, all_cats{i}) && ~isempty(plotData{k})
            has_samples = true;
            break;
        end
    end
    if has_samples
        cats_with_samples{end+1} = all_cats{i};
    end
end

nCats = length(cats_with_samples);

% Only create subplots if there are categories with LHS samples
if nCats > 0
    % Calculate subplot grid dimensions
    nCols = min(3, nCats);  % Maximum 3 columns
    nRows = ceil(nCats / nCols);

    for i = 1:nCats
        subplot(nRows, nCols, i); hold on; box on; grid on;
        
        % MODIFIED: Set labels with larger, bold font (size 32)
        xlabel('ATOT', 'FontWeight', 'bold', 'FontSize', 16);
        ylabel('APP', 'FontWeight', 'bold', 'FontSize', 16);
       % title(sprintf('Phase-Line: %s', cats_with_samples{i}), 'FontWeight', 'bold', 'FontSize', 24);
        
        % Format axes with larger font
        ax = gca;
        ax.XAxis.LineWidth = 4;
        ax.XAxis.Color = 'k';
        ax.YAxis.LineWidth = 4;
        ax.YAxis.Color = 'k';
        ax.FontSize = 16;  % Increased from 10 to 24 for axis numbers
        ax.FontWeight = 'bold';
        ax.Box = 'on';
        ax.GridLineStyle = ':';
        ax.GridAlpha = 0.6;
        ax.Layer = 'top';

        count = 0;
        legend_added = false;
        legend_items = {};
        legend_handles = [];

        % Start from k=2 to skip the base case (only LHS samples)
        for k = 2:numSamples
            if strcmp(category{k}, cats_with_samples{i}) && ~isempty(plotData{k})
                % Plot main branch with specified linewidth
                data = plotData{k};
                h_main = plot(data(:,1), data(:,2), 'b-', 'LineWidth', 4);  % Increased line width
                if ~legend_added
                    legend_handles = [legend_handles, h_main];
                    legend_items = [legend_items, 'Main branch'];
                end

                % Plot extended branches
                if ~isempty(extendedData{k})
                    for e = 1:length(extendedData{k})
                        ext = extendedData{k}{e};
                        if strcmp(ext.direction, 'backward')
                            h_back = plot(ext.data(:,1), ext.data(:,2), 'r--', 'LineWidth', 4);  % Increased line width
                            if ~legend_added && ~any(strcmp(legend_items, 'Backward ext'))
                                legend_handles = [legend_handles, h_back];
                                legend_items = [legend_items, 'Backward ext'];
                            end
                        else
                            h_for = plot(ext.data(:,1), ext.data(:,2), 'g--', 'LineWidth', 3);  % Increased line width
                            if ~legend_added && ~any(strcmp(legend_items, 'Forward ext'))
                                legend_handles = [legend_handles, h_for];
                                legend_items = [legend_items, 'Forward ext'];
                            end
                        end
                    end
                end

                % Mark LP points with larger markers
                if ~isempty(LP_points{k})
                    h_lp = plot(LP_points{k}(:,1), LP_points{k}(:,2), 'ro', ...
                         'MarkerSize', 12, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineWidth', 4);  % Increased marker size and line width
                    if ~legend_added && ~any(strcmp(legend_items, 'LP'))
                        legend_handles = [legend_handles, h_lp];
                        legend_items = [legend_items, 'LP'];
                    end
                end

                % Mark BP points with larger markers
                if ~isempty(BP_points{k})
                    h_bp = plot(BP_points{k}(:,1), BP_points{k}(:,2), 'gs', ...
                         'MarkerSize', 12, 'MarkerFaceColor', 'g', 'MarkerEdgeColor', 'k', 'LineWidth', 4);  % Increased marker size and line width
                    if ~legend_added && ~any(strcmp(legend_items, 'BP'))
                        legend_handles = [legend_handles, h_bp];
                        legend_items = [legend_items, 'BP'];
                    end
                end

                count = count + 1;
                legend_added = true;
            end
        end

        % Add legend with larger, bold font
        if ~isempty(legend_items)
            legend(legend_handles, legend_items, 'Location', 'best', 'FontSize', 20, 'FontWeight', 'bold');  % Increased legend font size
        end
        
        % Adjust axis limits to show zero line clearly
        y_limits = ylim;
        if y_limits(1) > 0
            ylim([0, y_limits(2) * 1.1]);
        elseif y_limits(2) < 0
            ylim([y_limits(1) * 1.1, 0]);
        end
    end

    sgtitle('Bifurcation Dynamics of LHS Samples (Extended Branches from BP)', ...
            'FontSize', 28, 'FontWeight', 'bold');  % Increased title size
    
    % Save figure with high resolution
    fig1_filename = fullfile(figures_dir, 'bifurcation_curves.png');
    saveas(gcf, fig1_filename);
    fprintf('Saved figure 1 to: %s\n', fig1_filename);
    
    % Also save as fig for editing
    fig1_mat_filename = fullfile(figures_dir, 'bifurcation_curves.fig');
    savefig(gcf, fig1_mat_filename);
    fprintf('Saved figure 1 as .fig to: %s\n', fig1_mat_filename);
else
    % Handle case with no valid categories
    clf;  % Clear the figure
    text(0.5, 0.5, 'No valid LHS samples to plot', ...
         'HorizontalAlignment', 'center', 'FontSize', 24, ...  % Increased font size
         'FontWeight', 'bold', 'VerticalAlignment', 'middle');
    axis off;
    
    % Save figure
    fig1_filename = fullfile(figures_dir, 'bifurcation_curves.png');
    saveas(gcf, fig1_filename);
    fprintf('Saved figure 1 to: %s\n', fig1_filename);
end

%% BLOCK VII PLOT 2: Statistics (LHS samples only)
%figure('Position', [200, 200, 1000, 400]);
figure(2)
% Extract LP counts for LHS samples only (skip base case)
lp_counts = zeros(numSamples-1, 1);  % -1 to exclude base case
for k = 2:numSamples  % Start from 2 to skip base case
    if ~isempty(all_sample_results{k})
        lp_counts(k-1) = all_sample_results{k}.lp_count;
    end
end

% Category counts for LHS samples only (skip base case)
lhs_categories = category(2:end);  % Exclude base case

cat_counts = [sum(strcmp(lhs_categories, 'LP only')), ...
              sum(strcmp(lhs_categories, 'BP only')), ...
              sum(strcmp(lhs_categories, 'LP+BP')), ...
              sum(strcmp(lhs_categories, 'No singularities')), ...
              sum(contains(lhs_categories, 'FAILED'))];

% Create bar plot with larger, bold formatting
h_bar = bar(cat_counts, 'FaceColor', [0.3, 0.6, 0.8], 'LineWidth', 4);  % Increased line width
set(gca, 'XTickLabel', {'LP only', 'BP only', 'LP+BP', 'No sing', 'Failed'});

% Format axes with larger font
ax = gca;
ax.XAxis.LineWidth = 4;
ax.XAxis.Color = 'k';
ax.YAxis.LineWidth = 4;
ax.YAxis.Color = 'k';
ax.FontSize = 16;  % Increased from 12 to 24 for axis numbers
ax.FontWeight = 'bold';
ax.Box = 'on';
ax.GridLineStyle = ':';
ax.GridAlpha = 0.6;
ax.Layer = 'top';

ylabel('Count', 'FontWeight', 'bold', 'FontSize', 32);  % Increased font size
title('Category Distribution (LHS Samples Only)', 'FontWeight', 'bold', 'FontSize', 16);  % Increased font size
grid on;

% Add numbers on bars with larger, bold font
for i = 1:length(cat_counts)
    text(i, cat_counts(i), num2str(cat_counts(i)), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
         'FontSize', 16, 'FontWeight', 'bold');  % Increased font size
end

% Save figure
fig2_filename = fullfile(figures_dir, 'statistics.png');
saveas(gcf, fig2_filename);
fprintf('Saved figure 2 to: %s\n', fig2_filename);

% Also save as fig for editing
fig2_mat_filename = fullfile(figures_dir, 'statistics.fig');
savefig(gcf, fig2_mat_filename);
fprintf('Saved figure 2 as .fig to: %s\n', fig2_mat_filename);

%%  BLOCK VIII: Display summary (LHS samples only)
fprintf('\n========== SUMMARY (LHS Samples Only) ==========\n');
fprintf('Total LHS samples: %d\n', numSamples - 1);
fprintf('LP only: %d\n', cat_counts(1));
fprintf('BP only: %d\n', cat_counts(2));
fprintf('LP+BP: %d\n', cat_counts(3));
fprintf('No singularities: %d\n', cat_counts(4));
fprintf('Failed: %d\n', cat_counts(5));
fprintf('\n=== DONE ===\n');

%% BLOCK IX: Export parameters and dynamics to Excel file in specified format
fprintf('\n========== Exporting to Excel ==========\n');

filename = fullfile(output_dir, 'kinetic_parameters_dynamics.xlsx');

% Create cell array for the data
% Each row will be a parameter, each column will be a sample
num_lhs_samples = numSamples;  % Including base case

% Initialize cell array for all data (including headers)
% Rows: parameters + dynamics row, Columns: samples + first column for labels
excel_data = cell(numParams + 1, num_lhs_samples + 1);

% Add row labels (first column)
for p = 1:numParams
    excel_data{p, 1} = param_names{p};
end
excel_data{numParams + 1, 1} = 'Dynamics';

% Add data for each sample
for s = 1:num_lhs_samples
    % Add header for this sample (optional - can be empty or sample number)
    % excel_data{1, s+1} = sprintf('Sample %d', s);
    
    % Add parameter values for this sample
    for p = 1:numParams
        param_name = param_names{p};
        param_value = paramSamples(s, p);
        excel_data{p, s+1} = sprintf('par %s = %g', param_name, param_value);
    end
    
    % Add dynamics for this sample
    if ~isempty(category{s})
        excel_data{numParams + 1, s+1} = category{s};
    else
        excel_data{numParams + 1, s+1} = 'Unknown';
    end
end

% Write to Excel
writecell(excel_data, filename, 'Sheet', 1, 'WriteMode', 'overwrite');

fprintf('Results exported to: %s\n', filename);
fprintf('Exported %d parameters for %d samples\n', numParams, num_lhs_samples);
fprintf('Format: Each row contains "par [param_name] = [value]" for each sample\n');

% Optional: Create a second sheet with transposed format (samples as rows, parameters as columns)
% This is more useful for data analysis
transposed_data = cell(num_lhs_samples + 1, numParams + 2);

% Headers
transposed_data{1, 1} = 'Sample';
for p = 1:numParams
    transposed_data{1, p+1} = param_names{p};
end
transposed_data{1, numParams + 2} = 'Dynamics';

% Data
for s = 1:num_lhs_samples
    transposed_data{s+1, 1} = sprintf('Sample %d', s);
    for p = 1:numParams
        transposed_data{s+1, p+1} = paramSamples(s, p);
    end
    transposed_data{s+1, numParams + 2} = category{s};
end

% Write transposed format to second sheet
writecell(transposed_data, filename, 'Sheet', 'Samples_by_row', 'WriteMode', 'overwrite');

fprintf('\nAlso exported transposed format to sheet: "Samples_by_row"\n');
fprintf('  - Samples as rows, parameters as columns (easier for data analysis)\n');

% Display preview of the first few columns
fprintf('\nPreview of first 3 samples (columns 1-3):\n');
for p = 1:min(5, numParams)  % Show first 5 parameters
    fprintf('%s: %s | %s | %s\n', ...
        excel_data{p, 1}, ...
        excel_data{p, 2}, ...
        excel_data{p, 3}, ...
        excel_data{p, 4});
end
fprintf('Dynamics: %s | %s | %s\n', ...
    excel_data{numParams+1, 2}, ...
    excel_data{numParams+1, 3}, ...
    excel_data{numParams+1, 4});

%% BLOCK X: Save all workspace variables to .mat file
fprintf('\n========== Saving workspace to .mat file ==========\n');

mat_filename = fullfile(mat_dir, 'bifurcation_workspace.mat');
save(mat_filename, 'paramSamples', 'category', 'plotData', 'extendedData', ...
     'LP_points', 'BP_points', 'all_sample_results', 'param_names', ...
     'bounds', 'numSamples', 'numParams', 'cat_counts', 'lhs_categories');
fprintf('Workspace saved to: %s\n', mat_filename);

% Also save a summary text file
summary_filename = fullfile(output_dir, 'summary.txt');
fid = fopen(summary_filename, 'w');
fprintf(fid, 'Bifurcation Analysis Summary\n');
fprintf(fid, '============================\n\n');
%fprintf(fid, 'Analysis Date: %s\n', timestamp);
fprintf(fid, 'Output Directory: %s\n\n', output_dir);
fprintf(fid, 'Total LHS samples: %d\n', numSamples - 1);
fprintf(fid, 'LP only: %d\n', cat_counts(1));
fprintf(fid, 'BP only: %d\n', cat_counts(2));
fprintf(fid, 'LP+BP: %d\n', cat_counts(3));
fprintf(fid, 'No singularities: %d\n', cat_counts(4));
fprintf(fid, 'Failed: %d\n', cat_counts(5));
fclose(fid);
fprintf('Summary saved to: %s\n', summary_filename);

fprintf('\n========== ALL FILES SAVED SUCCESSFULLY ==========\n');
fprintf('Main output directory: %s\n', output_dir);
fprintf('  - Excel file: %s\n', filename);
fprintf('  - Figures: %s\n', figures_dir);
fprintf('  - MAT files: %s\n', mat_dir);
fprintf('  - Summary: %s\n', summary_filename);
fprintf('\n=== COMPLETE ===\n');