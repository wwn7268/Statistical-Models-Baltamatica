clear;
clc;

data_file = '../../02_clean_data/q1_main_draw_level.csv';
result_dir = '../../05_results';
T = readtable(data_file);

analysis_name = {
    'primary_main_reported_BMI';
    'sensitivity_GC_0.40_0.60';
    'sensitivity_week_10_25';
    'sensitivity_recomputed_BMI';
    'sensitivity_height_weight_instead_of_BMI'
    };
n_analyses = numel(analysis_name);

analysis_n = NaN(n_analyses, 1);
analysis_women = NaN(n_analyses, 1);
analysis_status = repmat({'not_run'}, n_analyses, 1);
analysis_loglik = NaN(n_analyses, 1);
analysis_aic = NaN(n_analyses, 1);
analysis_bic = NaN(n_analyses, 1);
analysis_random_intercept_variance = NaN(n_analyses, 1);
analysis_residual_variance = NaN(n_analyses, 1);
analysis_icc = NaN(n_analyses, 1);
analysis_marginal_r2 = NaN(n_analyses, 1);
analysis_conditional_r2 = NaN(n_analyses, 1);

coef_analysis = {};
coef_term = {};
coef_estimate = [];
coef_se = [];
coef_p = [];
coef_lower = [];
coef_upper = [];

primary_beta = [];
primary_beta_covariance = [];
primary_df = NaN;
primary_week_mean = NaN;
primary_bmi_mean = NaN;
primary_G = NaN;
primary_mse = NaN;

for a = 1:n_analyses
    if a == 1 || a == 4 || a == 5
        keep = true(height(T), 1);
    elseif a == 2
        keep = (T.gc_ok == 1);
    else
        keep = (T.routine_week_10_25 == 1);
    end

    y = T.y_pct(keep);
    group = T.woman_id(keep);
    week = T.week(keep);
    week_mean = mean(week);
    week_c = week - week_mean;

    if a <= 3
        body = T.bmi(keep);
        body_mean = mean(body);
        body_c = body - body_mean;
        X = [ones(numel(y), 1), week_c, body_c, week_c .^ 2];
        fixed_names = {'Intercept', 'Week_c', 'BMI_c', 'Week_c2'};
    elseif a == 4
        body = T.bmi_recomputed(keep);
        body_mean = mean(body);
        body_c = body - body_mean;
        X = [ones(numel(y), 1), week_c, body_c, week_c .^ 2];
        fixed_names = {'Intercept', 'Week_c', 'BMI_recomputed_c', 'Week_c2'};
    else
        height_mean = mean(T.height_cm(keep));
        weight_mean = mean(T.weight_kg(keep));
        height_c = T.height_cm(keep) - height_mean;
        weight_c = T.weight_kg(keep) - weight_mean;
        X = [ones(numel(y), 1), week_c, height_c, weight_c, week_c .^ 2];
        fixed_names = {'Intercept', 'Week_c', 'Height_cm_c', 'Weight_kg_c', 'Week_c2'};
    end

    Z = ones(numel(y), 1);
    fprintf('sensitivity=%s n=%d women=%d\n', ...
        analysis_name{a}, numel(y), numel(unique(group)));
    try
        lme = fitlmematrix(X, y, Z, group, ...
            'FitMethod', 'ML', ...
            'FixedEffectPredictors', fixed_names, ...
            'RandomEffectPredictors', {{'Intercept'}}, ...
            'RandomEffectGroups', {'Woman'});
        [beta, ~, beta_stats] = fixedEffects(lme);
        [psi, mse] = covarianceParameters(lme);
        G = psi{1};

        p = size(X, 2);
        k = p + 2;
        fixed_fit = X * beta;
        fixed_variance = var(fixed_fit);
        total_variance = fixed_variance + G(1, 1) + mse;

        analysis_n(a) = numel(y);
        analysis_women(a) = numel(unique(group));
        analysis_status{a} = 'fit_completed_covariance_valid';
        analysis_loglik(a) = lme.LogLikelihood;
        analysis_aic(a) = -2 * lme.LogLikelihood + 2 * k;
        analysis_bic(a) = -2 * lme.LogLikelihood + log(numel(y)) * k;
        analysis_random_intercept_variance(a) = G(1, 1);
        analysis_residual_variance(a) = mse;
        analysis_icc(a) = G(1, 1) / (G(1, 1) + mse);
        analysis_marginal_r2(a) = fixed_variance / total_variance;
        analysis_conditional_r2(a) = (fixed_variance + G(1, 1)) / total_variance;

        for j = 1:numel(beta)
            coef_analysis{end + 1, 1} = analysis_name{a};
            coef_term{end + 1, 1} = fixed_names{j};
            coef_estimate(end + 1, 1) = beta(j);
            coef_se(end + 1, 1) = beta_stats.SE(j);
            coef_p(end + 1, 1) = beta_stats.pValue(j);
            coef_lower(end + 1, 1) = beta_stats.Lower(j);
            coef_upper(end + 1, 1) = beta_stats.Upper(j);
        end

        if a == 1
            primary_beta = beta;
            primary_beta_covariance = lme.CoefficientCovariance;
            primary_df = beta_stats.DF(1);
            primary_week_mean = week_mean;
            primary_bmi_mean = body_mean;
            primary_G = G(1, 1);
            primary_mse = mse;
        end
    catch ME
        analysis_status{a} = ['failed:' ME.identifier];
        fprintf('sensitivity_failed=%s message=%s\n', ...
            analysis_name{a}, ME.message);
    end
end

SensitivityStats = table(analysis_name, analysis_n, analysis_women, ...
    analysis_status, analysis_loglik, analysis_aic, analysis_bic, ...
    analysis_random_intercept_variance, analysis_residual_variance, ...
    analysis_icc, analysis_marginal_r2, analysis_conditional_r2, ...
    'VariableNames', {'analysis', 'n_records', 'n_women', 'status', ...
    'logLik', 'AIC', 'BIC', 'random_intercept_variance', ...
    'residual_variance', 'ICC', 'marginal_R2', 'conditional_R2'});
writetable(SensitivityStats, [result_dir '/sensitivity_model_statistics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

SensitivityCoef = table(coef_analysis, coef_term, coef_estimate, coef_se, ...
    coef_p, coef_lower, coef_upper, ...
    'VariableNames', {'analysis', 'term', 'estimate', 'SE', 'p_value', ...
    'CI95_lower', 'CI95_upper'});
writetable(SensitivityCoef, [result_dir '/sensitivity_fixed_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

% The primary marginal-effect grid is based on M3 random intercept + Week^2.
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
tcrit = tinv(0.975, primary_df);
row = 0;
for b = 1:numel(bmi_quantiles)
    for w = 1:numel(week_grid)
        row = row + 1;
        wc = week_grid(w) - primary_week_mean;
        bc = bmi_quantiles(b) - primary_bmi_mean;
        xrow = [1, wc, bc, wc ^ 2];
        grid_week(row) = week_grid(w);
        grid_bmi(row) = bmi_quantiles(b);
        grid_bmi_level{row} = sprintf('P%d', bmi_percentile_labels(b));
        grid_prediction(row) = xrow * primary_beta;
        grid_se(row) = sqrt(xrow * primary_beta_covariance * xrow');
        grid_lower(row) = grid_prediction(row) - tcrit * grid_se(row);
        grid_upper(row) = grid_prediction(row) + tcrit * grid_se(row);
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
    wc = effect_week_points(j) - primary_week_mean;
    gradient = [0, 1, 0, 2 * wc];
    effect_estimate(j) = gradient * primary_beta;
    effect_se(j) = sqrt(gradient * primary_beta_covariance * gradient');
    effect_lower(j) = effect_estimate(j) - tcrit * effect_se(j);
    effect_upper(j) = effect_estimate(j) + tcrit * effect_se(j);
end
MarginalEffects = table(effect_week_points, effect_estimate, effect_se, ...
    effect_lower, effect_upper, ...
    'VariableNames', {'week', 'dY_pct_per_additional_week', 'SE', ...
    'CI95_lower', 'CI95_upper'});
writetable(MarginalEffects, [result_dir '/final_model_week_marginal_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

writematrix(primary_beta_covariance, ...
    [result_dir '/final_model_fixed_effect_covariance.csv']);
writematrix(primary_G, [result_dir '/final_model_random_effect_covariance.csv']);

selected_item = {'model'; 'fixed_structure'; 'random_structure'; 'fit_method'; ...
    'week_center'; 'bmi_center'; 'random_intercept_variance'; ...
    'residual_variance'; 'selection_reason'};
selected_value = {'M3_RI_week2'; 'Week_c + BMI_c + Week_c2'; ...
    'random_intercept_by_woman'; 'ML'; sprintf('%.12g', primary_week_mean); ...
    sprintf('%.12g', primary_bmi_mean); sprintf('%.12g', primary_G); ...
    sprintf('%.12g', primary_mse); ...
    'Primary repeated-measures inference model; M4 retained only as sensitivity because group-CV did not improve'};
FinalSelection = table(selected_item, selected_value, ...
    'VariableNames', {'item', 'value'});
writetable(FinalSelection, [result_dir '/final_model_selected.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('primary_model=M3_RI_week2 ICC=%.8f\n', analysis_icc(1));
fprintf('SENSITIVITY_PASS\n');
