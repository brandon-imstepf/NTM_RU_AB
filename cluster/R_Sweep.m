matdir = 'C:\Users\USER\Documents\Code\NTM_ru_ab\Transport_Network_Neumann\MatFiles';
trange_test = [linspace(0, 0.01, 11), linspace(0.012, 0.1, 15)];  % short, fast, just for form comparison

crowding_fns = {'linear','piecewise_linear','exp'};
kappa_vals   = [0, 5, 10, 25, 50, 100];

spread_final = nan(numel(crowding_fns), numel(kappa_vals));
burden_final = nan(numel(crowding_fns), numel(kappa_vals));
res_max_worst = nan(numel(crowding_fns), numel(kappa_vals));

for ci = 1:numel(crowding_fns)
    for ki = 1:numel(kappa_vals)
        [N,M,~,Vol,t,res_max_hist_run] = network_transport_model_Neu_func_ABmech(matdir, ...
            'alpha', 0, 'F_edge_0', 2, 'beta', 1e-6, 'gamma1', 0.001, ...
            'delta', 50, 'epsilon', 25, 'lambda1', 1e-2, ...
            'mu_r_0', 5, 'mu_r_L', 5, 'mu_u_0', 5, 'mu_u_L', 5, ...
            'init_rescale', 2e-2, 'frac', 0.92, 'axon_div', 'r1', ...
            'coupling_term', 'mu_u', 'kappa_mu_u', kappa_vals(ki), ...
            'kappa_mu_r', 1, 'kappa_delta', 1, 'kappa_epsilon', 1, ...
            'connectome_subset', 'Hippocampus+PC+RSP', 'resmesh', 'coarse', ...
            'trange', trange_test, 'solver', 'lsqnonlin', 'study', 'Hurtado', ...
            'abeta_mode', 'constant', 'B_const', 0.77, ...
            'crowding_fn', crowding_fns{ci}, 'eps_floor', 1e-6);

        i_zero = (N(:,1)==0);
        spread_series = sum(N(i_zero,:),1);
        spread_final(ci,ki) = spread_series(end);
        burden_final(ci,ki) = sum(Vol .* (N(:,end) + M(:,end)));
        res_max_worst(ci,ki) = max(res_max_hist_run);

        fprintf('%-16s kappa=%6.1f  spread=%.4f  burden=%.4g  res_max=%.4g\n', ...
            crowding_fns{ci}, kappa_vals(ki), spread_final(ci,ki), burden_final(ci,ki), res_max_worst(ci,ki));
    end
end

figure;
subplot(1,2,1); plot(kappa_vals, spread_final', 'o-', 'LineWidth', 1.5); legend(crowding_fns); xlabel('kappa\_mu\_u'); ylabel('spread\_final'); title('Spread final vs kappa, by crowding\_fn');
subplot(1,2,2); plot(kappa_vals, burden_final', 'o-', 'LineWidth', 1.5); legend(crowding_fns); xlabel('kappa\_mu\_u'); ylabel('burden\_final'); title('Burden final vs kappa, by crowding\_fn');