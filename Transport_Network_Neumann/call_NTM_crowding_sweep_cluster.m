% call_NTM_crowding_sweep_cluster.m
%
% Grid search comparing the three crowding_fn forms (the (1-R) motor-crowding
% fix) against each other and against the AB coupling strength, to see where
% they actually diverge and whether 'linear' (current production default)
% breaks down anywhere in the swept range.
%
% Modeled directly on call_NTM_brandontest_sweep_cluster.m: same
% segment-splitting logic, same try/catch + failures struct, same
% summary-scalar outputs. Key differences: calls the _ABmech function (static
% Abeta, crowding_fn exposed) instead of the production function, and does
% NOT hard-assert on NaNs in its segment -- a 'linear' run failing to
% converge at high epsilon is an expected, meaningful result here, not a bug.

clear; clc;

matdir = '/home/bimstepf/endor/vault/NTM_RU_AB/Transport_Network_Neumann/MatFiles';

% =========================================================================
% Baseline kinetic / boundary-flux parameters (same as existing sweep)
% =========================================================================
alpha_in    = 0;
F_edge_0_in = 2;
beta_in     = 1e-06;
gamma_in    = 0.001;
delta_in    = 50;
epsilon_nominal = 25;     % baseline epsilon; epsilon_frac scales this
lambda_in   = 1e-02;

up_in_0  = 5;   up_in_L  = 5;
rel_in_0 = 5;   rel_in_L = 5;

init_rescale = 2e-2;
frac         = 0.92;
axon_div     = 'r1';

% =========================================================================
% AB-mechanism parameters (static constant, grounded in ADNI Centiloid)
% =========================================================================
B_const_in = 0.77;
eps_floor_in = 1e-6;

solver_in = 'lsqnonlin';
if ~isempty(getenv('NTM_SOLVER'))
    solver_in = getenv('NTM_SOLVER');
end

% =========================================================================
% Sweep design
% =========================================================================
crowding_fns  = {'linear','piecewise_linear','exp'};   % 'linear' = what we have now
kappa_frac    = [0, 0.1, 0.5, 1, 2];                   % same axis as the original ANOVA sweep
epsilon_frac  = [0.5, 1, 2, 4, 8];                     % relative to epsilon_nominal=25

nCrowd = numel(crowding_fns);
nKappa = numel(kappa_frac);
nEps   = numel(epsilon_frac);
total_runs = nCrowd * nKappa * nEps;
sz = [nCrowd, nKappa, nEps];

in_slurm = ~isempty(getenv('SLURM_ARRAY_TASK_ID'));
if in_slurm
    if ~isempty(getenv('NTM_N_SEGMENTS'))
        n_segments = str2double(getenv('NTM_N_SEGMENTS'));
    else
        n_segments = str2double(getenv('SLURM_ARRAY_TASK_COUNT'));
    end
    task_id = str2double(getenv('SLURM_ARRAY_TASK_ID'));
else
    n_segments = 1; task_id = 0;
end

seg_size = ceil(total_runs / n_segments);
my_run_idx = (task_id*seg_size+1) : min((task_id+1)*seg_size, total_runs);
fprintf('Segment %d/%d handling runs %d-%d of %d\n', ...
    task_id+1, n_segments, my_run_idx(1), my_run_idx(end), total_runs);

run_count = 0;
res_max_worst = nan(nCrowd,nKappa,nEps);
spread_final  = nan(nCrowd,nKappa,nEps);
spread_t50    = nan(nCrowd,nKappa,nEps);
burden_final  = nan(nCrowd,nKappa,nEps);

connectome_subset_in = 'Hippocampus+PC+RSP';
resmesh_in           = 'coarse';
study_in             = 'Hurtado';

trange_in = [linspace(0, 0.01, 11), linspace(0.012, 0.1, 23), linspace(0.11, 0.25, 8), linspace(0.28, 0.5, 5)];

tic
failures = struct('run_idx', {}, 'crowding_fn', {}, 'kappa_frac', {}, 'epsilon_frac', {}, 'fail_x', {}, 'message', {});

for run_idx = my_run_idx
    [ci, ki, ei] = ind2sub(sz, run_idx);
    cf = crowding_fns{ci};
    kappa_mu_u_in = kappa_frac(ki) * up_in_0;
    epsilon_in    = epsilon_frac(ei) * epsilon_nominal;

    run_count = run_count + 1;
    fprintf('[%d/%d | seg %d/%d] crowding_fn=%s kappa_frac=%.2f epsilon_frac=%.2f (epsilon=%.1f)\n', ...
        run_idx, total_runs, task_id+1, n_segments, cf, kappa_frac(ki), epsilon_frac(ei), epsilon_in);
    try
        [N,M,~,Vol,t,res_max_hist_run] = network_transport_model_Neu_func_ABmech(matdir, ...
            'alpha',             alpha_in, ...
            'F_edge_0',          F_edge_0_in, ...
            'beta',              beta_in, ...
            'gamma1',            gamma_in, ...
            'delta',             delta_in, ...
            'epsilon',           epsilon_in, ...
            'lambda1',           lambda_in, ...
            'mu_r_0',            rel_in_0, ...
            'mu_r_L',            rel_in_L, ...
            'mu_u_0',            up_in_0, ...
            'mu_u_L',            up_in_L, ...
            'init_rescale',      init_rescale, ...
            'frac',              frac, ...
            'axon_div',          axon_div, ...
            'abeta_mode',        'constant', ...
            'B_const',           B_const_in, ...
            'crowding_fn',       cf, ...
            'eps_floor',         eps_floor_in, ...
            'coupling_term',     'mu_u', ...
            'kappa_mu_u',        kappa_mu_u_in, ...
            'connectome_subset', connectome_subset_in, ...
            'resmesh',           resmesh_in, ...
            'trange',            trange_in, ...
            'solver',            solver_in, ...
            'study',             study_in, ...
            'debug_terms',       false);   % parfor path -- this is a real run

        i_zero = (N(:,1)==0);
        spread_series = sum(N(i_zero,:),1);
        spread_final(ci,ki,ei) = spread_series(end);
        half = 0.5*spread_final(ci,ki,ei);
        idx = find(spread_series >= half,1,'first');
        if ~isempty(idx)
            spread_t50(ci,ki,ei) = t(idx);
        end
        res_max_worst(ci,ki,ei) = max(res_max_hist_run);
        burden_final(ci,ki,ei)  = sum(Vol .* (N(:,end) + M(:,end)));
    catch ME
        fail_x = NaN;
        tok = regexp(ME.message, 'Failure at t=([\d.eE+-]+)', 'tokens', 'once');
        if ~isempty(tok), fail_x = str2double(tok{1}); end
        failures(end+1) = struct('run_idx', run_idx, 'crowding_fn', cf, ...
            'kappa_frac', kappa_frac(ki), 'epsilon_frac', epsilon_frac(ei), ...
            'fail_x', fail_x, 'message', ME.message);
        fprintf('  FAILED [%d/%d] crowding_fn=%s kappa_frac=%.2f epsilon_frac=%.2f fail_x=%.4f\n', ...
            run_idx, total_runs, cf, kappa_frac(ki), epsilon_frac(ei), fail_x);
    end
end

n_failed = numel(failures);
fprintf('Segment %d/%d: %d/%d runs failed (expected for ''linear'' at high epsilon -- not a fatal condition here).\n', ...
    task_id+1, n_segments, n_failed, numel(my_run_idx));

outdir = fileparts(mfilename('fullpath'));
save(fullfile(outdir, sprintf('crowding_sweep_output_task%02d_%s.mat', task_id, solver_in)), ...
    'task_id','n_segments','sz','crowding_fns','kappa_frac','epsilon_frac', ...
    'spread_final','spread_t50','burden_final','res_max_worst','failures','solver_in','B_const_in');
