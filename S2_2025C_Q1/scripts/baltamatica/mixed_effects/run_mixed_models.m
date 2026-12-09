clear;
clc;

data_file = '../../02_clean_data/q1_main_draw_level.csv';
result_dir = '../../05_results';

T = readtable(data_file);
y = T.y_pct;
group = T.woman_id;
week_mean = mean(T.week);
bmi_mean = mean(T.bmi);
week_c = T.week - week_mean;
bmi_c = T.bmi - bmi_mean;
n = numel(y);

fixed_spec = {'linear'; 'week2'; 'interaction'; 'week2_interaction'};
fixed_design = {
    [ones(n, 1), week_c, bmi_c];
    [ones(n, 1), week_c, bmi_c, week_c .^ 2];
    [ones(n, 1), week_c, bmi_c, week_c .* bmi_c];
    [ones(n, 1), week_c, bmi_c, week_c .^ 2, week_c .* bmi_c]
    };
fixed_names = {
    {'Intercept', 'Week_c', 'BMI_c'};
    {'Intercept', 'Week_c', 'BMI_c', 'Week_c2'};
    {'Intercept', 'Week_c', 'BMI_c', 'Week_c_x_BMI_c'};
    {'Intercept', 'Week_c', 'BMI_c', 'Week_c2', 'Week_c_x_BMI_c'}
    };

model_name = cell(8, 1);
random_structure = cell(8, 1);
fixed_structure = cell(8, 1);
fit_status = repmat({'not_run'}, 8, 1);
p_fixed = NaN(8, 1);
n_parameters = NaN(8, 1);
loglik = NaN(8, 1);
aic = NaN(8, 1);
bic = NaN(8, 1);
fixed_variance = NaN(8, 1);
average_random_variance = NaN(8, 1);
residual_variance = NaN(8, 1);
icc_at_mean_week = NaN(8, 1);
marginal_r2 = NaN(8, 1);
conditional_r2 = NaN(8, 1);
marginal_training_rmse = NaN(8, 1);
marginal_training_mae = NaN(8, 1);
conditional_training_rmse = NaN(8, 1);
conditional_training_mae = NaN(8, 1);
conditional_jb_stat = NaN(8, 1);
conditional_jb_p = NaN(8, 1);
conditional_bp_stat = NaN(8, 1);
conditional_bp_p = NaN(8, 1);
random_cov_min_eigenvalue = NaN(8, 1);

coef_model = {};
coef_term = {};
coef_estimate = [];
coef_se = [];
coef_t = [];
coef_df = [];
coef_p = [];
coef_lower = [];
coef_upper = [];
coef_standardized = [];

cov_model = {};
cov_component_1 = {};
cov_component_2 = {};
cov_value = [];
cov_derived = {};

prediction_marginal = NaN(n, 8);
prediction_conditional = NaN(n, 8);
residual_conditional = NaN(n, 8);
coef_covariance = cell(8, 1);
fitted_beta = cell(8, 1);
fitted_psi = cell(8, 1);
fitted_mse = NaN(8, 1);
fitted_df = NaN(8, 1);

row = 0;
for random_type = 1:2
    for spec = 1:4
        row = row + 1;
        X = fixed_design{spec};
        names = fixed_names{spec};
        if random_type == 1
            model_name{row} = ['M3_RI_' fixed_spec{spec}];
            random_structure{row} = 'random_intercept_by_woman';
            Z = ones(n, 1);
            random_names = {{'Intercept'}};
            q_covariance = 1;
        else
            model_name{row} = ['M4_RS_' fixed_spec{spec}];
            random_structure{row} = 'correlated_random_intercept_week_slope_by_woman';
            Z = [ones(n, 1), week_c];
            random_names = {{'Intercept', 'Week_c'}};
            q_covariance = 3;
        end
        fixed_structure{row} = fixed_spec{spec};

        fprintf('fitting=%s\n', model_name{row});
        try
            lme = fitlmematrix(X, y, Z, group, ...
                'FitMethod', 'ML', ...
                'FixedEffectPredictors', names, ...
                'RandomEffectPredictors', random_names, ...
                'RandomEffectGroups', {'Woman'});
            [beta, ~, beta_stats] = fixedEffects(lme);
            [psi, mse] = covarianceParameters(lme);
            G = psi{1};
            conditional_fit = fitted(lme);
            marginal_fit = X * beta;
            conditional_residual = y - conditional_fit;

            fit_status{row} = 'fit_completed_covariance_valid';
            p = size(X, 2);
            k = p + q_covariance + 1;
            p_fixed(row) = p;
            n_parameters(row) = k;
            loglik(row) = lme.LogLikelihood;
            aic(row) = -2 * loglik(row) + 2 * k;
            bic(row) = -2 * loglik(row) + log(n) * k;

            fixed_fit = X * beta;
            fixed_variance(row) = var(fixed_fit);
            if random_type == 1
                observation_random_variance = repmat(G(1, 1), n, 1);
            else
                observation_random_variance = G(1, 1) + ...
                    2 .* week_c .* G(1, 2) + (week_c .^ 2) .* G(2, 2);
            end
            average_random_variance(row) = mean(observation_random_variance);
            residual_variance(row) = mse;
            icc_at_mean_week(row) = G(1, 1) / (G(1, 1) + mse);
            total_variance = fixed_variance(row) + average_random_variance(row) + mse;
            marginal_r2(row) = fixed_variance(row) / total_variance;
            conditional_r2(row) = (fixed_variance(row) + ...
                average_random_variance(row)) / total_variance;

            prediction_marginal(:, row) = marginal_fit;
            prediction_conditional(:, row) = conditional_fit;
            residual_conditional(:, row) = conditional_residual;
            marginal_training_rmse(row) = sqrt(mean((y - marginal_fit) .^ 2));
            marginal_training_mae(row) = mean(abs(y - marginal_fit));
            conditional_training_rmse(row) = sqrt(mean(conditional_residual .^ 2));
            conditional_training_mae(row) = mean(abs(conditional_residual));

            [~, conditional_jb_p(row), conditional_jb_stat(row)] = ...
                jbtest(conditional_residual);
            bp_model = fitlm(X(:, 2:end), conditional_residual .^ 2);
            bp_residual = bp_model.Residuals.Raw;
            bp_response = conditional_residual .^ 2;
            bp_sst = sum((bp_response - mean(bp_response)) .^ 2);
            bp_r2 = 1 - sum(bp_residual .^ 2) / bp_sst;
            conditional_bp_stat(row) = n * bp_r2;
            conditional_bp_p(row) = 1 - chi2cdf(conditional_bp_stat(row), p - 1);

            random_eigenvalues = eig(G);
            random_cov_min_eigenvalue(row) = min(random_eigenvalues);
            if ~all(isfinite(G(:))) || random_cov_min_eigenvalue(row) < -1e-8
                fit_status{row} = 'fit_completed_invalid_random_covariance';
            end

            coef_covariance{row} = lme.CoefficientCovariance;
            fitted_beta{row} = beta;
            fitted_psi{row} = G;
            fitted_mse(row) = mse;
            fitted_df(row) = beta_stats.DF(1);

            for j = 1:p
                coef_model{end + 1, 1} = model_name{row};
                coef_term{end + 1, 1} = names{j};
                coef_estimate(end + 1, 1) = beta(j);
                coef_se(end + 1, 1) = beta_stats.SE(j);
                coef_t(end + 1, 1) = beta_stats.tStat(j);
                coef_df(end + 1, 1) = beta_stats.DF(j);
                coef_p(end + 1, 1) = beta_stats.pValue(j);
                coef_lower(end + 1, 1) = beta_stats.Lower(j);
                coef_upper(end + 1, 1) = beta_stats.Upper(j);
                if j == 1
                    coef_standardized(end + 1, 1) = NaN;
                else
                    coef_standardized(end + 1, 1) = ...
                        beta(j) * std(X(:, j)) / std(y);
                end
            end

            if random_type == 1
                cov_model{end + 1, 1} = model_name{row};
                cov_component_1{end + 1, 1} = 'Intercept';
                cov_component_2{end + 1, 1} = 'Intercept';
                cov_value(end + 1, 1) = G(1, 1);
                cov_derived{end + 1, 1} = 'variance';
            else
                components = {'Intercept', 'Week_c'};
                for a = 1:2
                    for b = a:2
                        cov_model{end + 1, 1} = model_name{row};
                        cov_component_1{end + 1, 1} = components{a};
                        cov_component_2{end + 1, 1} = components{b};
                        cov_value(end + 1, 1) = G(a, b);
                        cov_derived{end + 1, 1} = 'covariance';
                    end
                end
                cov_model{end + 1, 1} = model_name{row};
                cov_component_1{end + 1, 1} = 'Intercept';
                cov_component_2{end + 1, 1} = 'Week_c';
                cov_value(end + 1, 1) = G(1, 2) / sqrt(G(1, 1) * G(2, 2));
                cov_derived{end + 1, 1} = 'correlation';
            end
            cov_model{end + 1, 1} = model_name{row};
            cov_component_1{end + 1, 1} = 'Residual';
            cov_component_2{end + 1, 1} = 'Residual';
            cov_value(end + 1, 1) = mse;
            cov_derived{end + 1, 1} = 'variance';
        catch ME
            fit_status{row} = ['failed:' ME.identifier];
            fprintf('fit_failed=%s message=%s\n', model_name{row}, ME.message);
        end
    end
end

MixedModelTable = table(model_name, fixed_structure, random_structure, fit_status, ...
    p_fixed, n_parameters, loglik, aic, bic, fixed_variance, ...
    average_random_variance, residual_variance, icc_at_mean_week, marginal_r2, ...
    conditional_r2, marginal_training_rmse, marginal_training_mae, ...
    conditional_training_rmse, conditional_training_mae, conditional_jb_stat, ...
    conditional_jb_p, conditional_bp_stat, conditional_bp_p, ...
    random_cov_min_eigenvalue, ...
    'VariableNames', {'model', 'fixed_structure', 'random_structure', ...
    'fit_status', 'n_fixed_effects', 'n_parameters', 'logLik', 'AIC', 'BIC', ...
    'fixed_effect_variance', 'average_random_effect_variance', ...
    'residual_variance', 'ICC_at_mean_week', 'marginal_R2', 'conditional_R2', ...
    'marginal_training_RMSE', 'marginal_training_MAE', ...
    'conditional_training_RMSE', 'conditional_training_MAE', ...
    'conditional_Jarque_Bera_stat', 'conditional_Jarque_Bera_p', ...
    'conditional_Breusch_Pagan_stat', 'conditional_Breusch_Pagan_p', ...
    'random_cov_min_eigenvalue'});
writetable(MixedModelTable, [result_dir '/mixed_model_statistics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

MixedCoefTable = table(coef_model, coef_term, coef_estimate, coef_se, coef_t, ...
    coef_df, coef_p, coef_lower, coef_upper, coef_standardized, ...
    'VariableNames', {'model', 'term', 'estimate', 'SE', 't_stat', 'DF', ...
    'p_value', 'CI95_lower', 'CI95_upper', 'standardized_effect'});
writetable(MixedCoefTable, [result_dir '/mixed_model_fixed_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

MixedCovTable = table(cov_model, cov_component_1, cov_component_2, cov_value, ...
    cov_derived, ...
    'VariableNames', {'model', 'component_1', 'component_2', 'value', 'quantity'});
writetable(MixedCovTable, [result_dir '/mixed_model_covariance.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

lrt_fixed_structure = fixed_spec;
lrt_stat = NaN(4, 1);
lrt_df = repmat(2, 4, 1);
lrt_p = NaN(4, 1);
ri_aic = NaN(4, 1);
rs_aic = NaN(4, 1);
ri_bic = NaN(4, 1);
rs_bic = NaN(4, 1);
for spec = 1:4
    ri_row = spec;
    rs_row = 4 + spec;
    lrt_stat(spec) = 2 * (loglik(rs_row) - loglik(ri_row));
    lrt_p(spec) = 1 - chi2cdf(max(0, lrt_stat(spec)), lrt_df(spec));
    ri_aic(spec) = aic(ri_row);
    rs_aic(spec) = aic(rs_row);
    ri_bic(spec) = bic(ri_row);
    rs_bic(spec) = bic(rs_row);
end
LRTTable = table(lrt_fixed_structure, lrt_stat, lrt_df, lrt_p, ...
    ri_aic, rs_aic, ri_bic, rs_bic, ...
    'VariableNames', {'fixed_structure', 'LRT_stat', 'df', 'p_value', ...
    'random_intercept_AIC', 'random_slope_AIC', ...
    'random_intercept_BIC', 'random_slope_BIC'});
writetable(LRTTable, [result_dir '/random_slope_lrt.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

PredictionTable = table(T.draw_id, T.woman_id, y, ...
    prediction_marginal(:, 1), prediction_conditional(:, 1), residual_conditional(:, 1), ...
    prediction_marginal(:, 2), prediction_conditional(:, 2), residual_conditional(:, 2), ...
    prediction_marginal(:, 5), prediction_conditional(:, 5), residual_conditional(:, 5), ...
    prediction_marginal(:, 6), prediction_conditional(:, 6), residual_conditional(:, 6), ...
    'VariableNames', {'draw_id', 'woman_id', 'observed_y_pct', ...
    'RI_linear_marginal', 'RI_linear_conditional', 'RI_linear_residual', ...
    'RI_week2_marginal', 'RI_week2_conditional', 'RI_week2_residual', ...
    'RS_linear_marginal', 'RS_linear_conditional', 'RS_linear_residual', ...
    'RS_week2_marginal', 'RS_week2_conditional', 'RS_week2_residual'});
writetable(PredictionTable, [result_dir '/mixed_predictions_residuals.csv']);

valid_model = strcmp(fit_status, 'fit_completed_covariance_valid');
valid_aic = aic;
valid_aic(~valid_model) = Inf;
[~, best_row] = min(valid_aic);
best_model_name = model_name{best_row};
best_X = fixed_design{mod(best_row - 1, 4) + 1};
best_beta = fitted_beta{best_row};
best_G = fitted_psi{best_row};
best_mse = fitted_mse(best_row);
best_cov_beta = coef_covariance{best_row};
best_df = fitted_df(best_row);
best_spec = fixed_structure{best_row};

bmi_quantiles = prctile(T.bmi, [25, 50, 75]);
bmi_percentile_labels = [25, 50, 75];
week_grid = linspace(max(10, min(T.week)), min(25, max(T.week)), 121)';
grid_rows = numel(week_grid) * numel(bmi_quantiles);
grid_week = NaN(grid_rows, 1);
grid_bmi = NaN(grid_rows, 1);
grid_bmi_level = cell(grid_rows, 1);
grid_prediction = NaN(grid_rows, 1);
grid_se = NaN(grid_rows, 1);
grid_lower = NaN(grid_rows, 1);
grid_upper = NaN(grid_rows, 1);
tcrit = tinv(0.975, best_df);
krow = 0;
for b = 1:numel(bmi_quantiles)
    for w = 1:numel(week_grid)
        krow = krow + 1;
        wc = week_grid(w) - week_mean;
        bc = bmi_quantiles(b) - bmi_mean;
        if strcmp(best_spec, 'linear')
            xrow = [1, wc, bc];
        elseif strcmp(best_spec, 'week2')
            xrow = [1, wc, bc, wc ^ 2];
        elseif strcmp(best_spec, 'interaction')
            xrow = [1, wc, bc, wc * bc];
        else
            xrow = [1, wc, bc, wc ^ 2, wc * bc];
        end
        grid_week(krow) = week_grid(w);
        grid_bmi(krow) = bmi_quantiles(b);
        grid_bmi_level{krow} = sprintf('P%d', bmi_percentile_labels(b));
        grid_prediction(krow) = xrow * best_beta;
        grid_se(krow) = sqrt(xrow * best_cov_beta * xrow');
        grid_lower(krow) = grid_prediction(krow) - tcrit * grid_se(krow);
        grid_upper(krow) = grid_prediction(krow) + tcrit * grid_se(krow);
    end
end
EffectGrid = table(grid_week, grid_bmi, grid_bmi_level, grid_prediction, ...
    grid_se, grid_lower, grid_upper, ...
    'VariableNames', {'week', 'BMI', 'BMI_level', 'predicted_Y_pct', ...
    'SE_mean', 'CI95_lower', 'CI95_upper'});
writetable(EffectGrid, [result_dir '/final_model_effect_grid.csv']);

effect_week_points = [12; 16; 20; 24];
effect_estimate = NaN(4, 1);
effect_se = NaN(4, 1);
effect_lower = NaN(4, 1);
effect_upper = NaN(4, 1);
for j = 1:4
    wc = effect_week_points(j) - week_mean;
    if strcmp(best_spec, 'week2') || strcmp(best_spec, 'week2_interaction')
        gradient = zeros(1, numel(best_beta));
        gradient(2) = 1;
        gradient(4) = 2 * wc;
    else
        gradient = zeros(1, numel(best_beta));
        gradient(2) = 1;
    end
    effect_estimate(j) = gradient * best_beta;
    effect_se(j) = sqrt(gradient * best_cov_beta * gradient');
    effect_lower(j) = effect_estimate(j) - tcrit * effect_se(j);
    effect_upper(j) = effect_estimate(j) + tcrit * effect_se(j);
end
MarginalEffectTable = table(effect_week_points, effect_estimate, effect_se, ...
    effect_lower, effect_upper, ...
    'VariableNames', {'week', 'dY_pct_per_additional_week', 'SE', ...
    'CI95_lower', 'CI95_upper'});
writetable(MarginalEffectTable, [result_dir '/final_model_week_marginal_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

writematrix(best_cov_beta, [result_dir '/final_model_fixed_effect_covariance.csv']);
writematrix(best_G, [result_dir '/final_model_random_effect_covariance.csv']);

selected_item = {'model'; 'fixed_structure'; 'fit_method'; 'week_center'; ...
    'bmi_center'; 'residual_variance'; 'random_intercept_variance'; ...
    'random_week_slope_variance'};
if size(best_G, 1) >= 2
    best_random_slope_variance = best_G(2, 2);
else
    best_random_slope_variance = NaN;
end
selected_value = {best_model_name; best_spec; 'ML'; sprintf('%.12g', week_mean); ...
    sprintf('%.12g', bmi_mean); sprintf('%.12g', best_mse); ...
    sprintf('%.12g', best_G(1, 1)); ...
    sprintf('%.12g', best_random_slope_variance)};
SelectedTable = table(selected_item, selected_value, ...
    'VariableNames', {'item', 'value'});
writetable(SelectedTable, [result_dir '/mixed_model_aic_selected.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('best_mixed_AIC_model=%s\n', best_model_name);
fprintf('best_mixed_AIC=%.8f BIC=%.8f\n', aic(best_row), bic(best_row));
fprintf('best_marginal_R2=%.8f conditional_R2=%.8f\n', ...
    marginal_r2(best_row), conditional_r2(best_row));
fprintf('MIXED_MODELS_PASS\n');
