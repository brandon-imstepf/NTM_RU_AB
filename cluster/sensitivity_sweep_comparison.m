% Cluster comparison script of fsolve to lsq:
lsq = load('sensitivity_sweep_output_lsqnonlin.mat');
fs  = load('sensitivity_sweep_output_fsolve.mat');

% Only compare cells where fsolve actually converged
overlap = ~isnan(fs.spread_final) & ~isnan(lsq.spread_final);
fprintf('Comparable cells: %d/%d\n', nnz(overlap), numel(overlap));

metrics = {'spread_final','burden_final','res_max_worst'};  % spread_t50 handled separately (can be NaN even when converged)

for m = 1:numel(metrics)
    name = metrics{m};
    a = lsq.(name)(overlap);
    b = fs.(name)(overlap);
    rel_diff = abs(a - b) ./ max(abs(b), eps);
    fprintf('\n--- %s ---\n', name);
    fprintf('  median rel diff: %.4g\n', median(rel_diff));
    fprintf('  mean   rel diff: %.4g\n', mean(rel_diff));
    fprintf('  max    rel diff: %.4g\n', max(rel_diff));
    fprintf('  corr(lsq,fsolve): %.4f\n', corr(a(:), b(:)));
end

% spread_t50: both can be NaN (never crossed half-max) -- compare only where both defined
t50_overlap = overlap & ~isnan(lsq.spread_t50) & ~isnan(fs.spread_t50);
a = lsq.spread_t50(t50_overlap); b = fs.spread_t50(t50_overlap);
rel_diff_t50 = abs(a - b) ./ max(abs(b), eps);
fprintf('\n--- spread_t50 (n=%d of %d overlap cells) ---\n', nnz(t50_overlap), nnz(overlap));
fprintf('  median rel diff: %.4g\n  mean rel diff: %.4g\n  max rel diff: %.4g\n', ...
    median(rel_diff_t50), mean(rel_diff_t50), max(rel_diff_t50));

% Flag the worst-agreeing cells (by spread_final) with human-readable params
rel_diff_sf = abs(lsq.spread_final(overlap) - fs.spread_final(overlap)) ./ max(abs(fs.spread_final(overlap)), eps);
idx_overlap = find(overlap);
[~, order] = sort(rel_diff_sf, 'descend');
fprintf('\nWorst 10 spread_final disagreements:\n');
for k = 1:min(10, numel(order))
    gi = idx_overlap(order(k));
    [ti,ki,ri,di] = ind2sub(size(lsq.spread_final), gi);
    fprintf('  term=%s kappa_frac=%.2f r_frac=%.2f Dif_frac=%.2f : lsq=%.4g fsolve=%.4g (rel diff %.2f%%)\n', ...
        lsq.coupling_terms{ti}, lsq.kappa_frac(ki), lsq.r_frac(ri), lsq.Dif_frac(di), ...
        lsq.spread_final(gi), fs.spread_final(gi), 100*rel_diff_sf(order(k)));
end


sz = size(lsq.spread_final);  % [nTerms, nKappa, nR, nDif]

for ti = 1:sz(1)
    fprintf('\n=== term: %s ===\n', lsq.coupling_terms{ti});
    base_spread = squeeze(lsq.spread_final(ti,1,:,:));      % kappa_frac(1) == 0
    base_burden = squeeze(lsq.burden_final(ti,1,:,:));     
    for ki = 2:sz(2)
        coupled_spread = squeeze(lsq.spread_final(ti,ki,:,:));
        coupled_burden = squeeze(lsq.burden_final(ti,ki,:,:));
        delta_spread = coupled_spread - base_spread;
        delta_burden = coupled_burden - base_burden;
        fprintf('  kappa_frac=%.2f: mean spread_final delta=%.4g, max |delta|=%.4g\n', ...
            lsq.kappa_frac(ki), mean(delta_spread(:),'omitnan'), max(abs(delta_spread(:)),[],'omitnan'));
        fprintf('  kappa_frac=%.2f: mean burden_final delta=%.4g, max |delta|=%.4g\n', ...
            lsq.kappa_frac(ki), mean(delta_burden(:),'omitnan'), max(abs(delta_burden(:)),[],'omitnan'));
    end
end

% ANOVA
fprintf('-----------------------------\n')
fprintf('-----------ANOVA-------------\n')
fprintf('-----------------------------\n')
for ti = 1:sz(1)
    [Kg, Rg, Dg] = ndgrid(lsq.kappa_frac, lsq.r_frac, lsq.Dif_frac);
    k = Kg(:); r = Rg(:); df = Dg(:);

    Y = squeeze(lsq.res_max_worst(ti,:,:,:));
    y = log10(Y(:));           % log-transform: residual spans orders of magnitude
    valid = ~isnan(y) & ~isinf(y);

    [p, tbl] = anovan(y(valid), {k(valid), r(valid), df(valid)}, ...
        'model', 'interaction', 'varnames', {'kappa_frac','r_frac','Dif_frac'}, 'display', 'off');

    err_row   = find(strcmp(tbl(:,1), 'Error'));
    total_row = find(strcmp(tbl(:,1), 'Total'));
    source_rows = 2:err_row-1;
    SS = cell2mat(tbl(source_rows,2));
    total_SS = tbl{total_row,2};

    fprintf('\n=== term=%s, metric=log10(res_max_worst) ===\n', lsq.coupling_terms{ti});
    for s = 1:numel(source_rows)
        fprintf('  %-22s SS=%.4g (%5.1f%% of total), p=%.3g\n', ...
            tbl{source_rows(s),1}, SS(s), 100*SS(s)/total_SS, p(s));
    end
end