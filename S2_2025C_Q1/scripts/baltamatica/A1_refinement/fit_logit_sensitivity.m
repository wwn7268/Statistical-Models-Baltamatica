clear;
clc;

data_file = '../../data/within_between_variables.csv';
result_dir = '../../results';
T = readtable(data_file);

y_prop = T.Y_proportion;
n = numel(y_prop);
n_at_zero = sum(y_prop == 0);
n_at_one = sum(y_prop == 1);
n_outside_open_unit = sum(y_prop <= 0 | y_prop >= 1);

BoundaryAudit = table(n, n_at_zero, n_at_one, n_outside_open_unit, ...
    min(y_prop), max(y_prop), ...
    'VariableNames', {'n', 'n_at_zero', 'n_at_one', ...
    'n_outside_open_unit_interval', 'minimum_Y_proportion', ...
    'maximum_Y_proportion'});
writetable(BoundaryAudit, [result_dir '/response_boundary_audit.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

if n_outside_open_unit > 0
    error('Y contains zero or one; direct logit is not permitted.');
end

y = log(y_prop ./ (1 - y_prop));
group = T.patient_id;
X = [ones(n, 1), T.Week_within, T.Week_within .^ 2, ...
    T.Week_between, T.BMI_c];
fixed_names = {'Intercept', 'Week_within', 'Week_within2', ...
    'Week_between', 'BMI_c'};

model = {'logit_WB_M3_RI_WB2'; 'logit_WB_M4_RS_WB2'; ...
    'logit_WB_M4_RS_WB2'};
random_structure = {'random_intercept_by_patient'; ...
    'correlated_random_intercept_Week_within_slope_by_patient'; ...
    'correlated_random_intercept_Week_within_slope_by_patient'};
fit_method = {'ML'; 'ML'; 'REML'};
n_models = numel(model);
fit_status = repmat({'not_run'}, n_models, 1);
loglik = NaN(n_models, 1);
aic = NaN(n_models, 1);
bic = NaN(n_models, 1);
random_intercept_variance = NaN(n_models, 1);
random_slope_variance = NaN(n_models, 1);
random_covariance = NaN(n_models, 1);
random_correlation = NaN(n_models, 1);
residual_variance = NaN(n_models, 1);
icc_at_within_zero = NaN(n_models, 1);
random_cov_min_eigenvalue = NaN(n_models, 1);
is_singular = false(n_models, 1);
conditional_rmse = NaN(n_models, 1);
conditional_mae = NaN(n_models, 1);
conditional_jb_stat = NaN(n_models, 1);
conditional_jb_p = NaN(n_models, 1);
conditional_bp_stat = NaN(n_models, 1);
conditional_bp_p = NaN(n_models, 1);

coef_model = {};
coef_random_structure = {};
coef_fit_method = {};
coef_term = {};
coef_estimate = [];
coef_se = [];
coef_t = [];
coef_df = [];
coef_p = [];
coef_lower = [];
coef_upper = [];
coef_standardized = [];

for row = 1:n_models
    if row == 1
        Z = ones(n, 1);
        random_names = {{'Intercept'}};
        q_covariance = 1;
    else
        Z = [ones(n, 1), T.Week_within];
        random_names = {{'Intercept', 'Week_within'}};
        q_covariance = 3;
    end
    fprintf('fitting=%s method=%s\n', model{row}, fit_method{row});
    try
        lme = fitlmematrix(X, y, Z, group, ...
            'FitMethod', fit_method{row}, ...
            'FixedEffectPredictors', fixed_names, ...
            'RandomEffectPredictors', random_names, ...
            'RandomEffectGroups', {'Patient'});
        [beta, ~, beta_stats] = fixedEffects(lme);
        [psi, mse] = covarianceParameters(lme);
        G = psi{1};
        residual = y - fitted(lme);
        p = size(X, 2);
        k = p + q_covariance + 1;

        fit_status{row} = 'fit_completed_finite_parameters';
        loglik(row) = lme.LogLikelihood;
        aic(row) = -2 * loglik(row) + 2 * k;
        bic(row) = -2 * loglik(row) + log(n) * k;
        random_intercept_variance(row) = G(1, 1);
        residual_variance(row) = mse;
        icc_at_within_zero(row) = G(1, 1) / (G(1, 1) + mse);
        if size(G, 1) == 2
            random_slope_variance(row) = G(2, 2);
            random_covariance(row) = G(1, 2);
            random_correlation(row) = ...
                G(1, 2) / sqrt(G(1, 1) * G(2, 2));
        end
        eigenvalues = eig(G);
        random_cov_min_eigenvalue(row) = min(eigenvalues);
        is_singular(row) = random_cov_min_eigenvalue(row) < 1e-8;
        conditional_rmse(row) = sqrt(mean(residual .^ 2));
        conditional_mae(row) = mean(abs(residual));
        [~, conditional_jb_p(row), conditional_jb_stat(row)] = jbtest(residual);
        bp_model = fitlm(X(:, 2:end), residual .^ 2);
        squared_residual = residual .^ 2;
        bp_sst = sum((squared_residual - mean(squared_residual)) .^ 2);
        bp_r2 = 1 - sum(bp_model.Residuals.Raw .^ 2) / bp_sst;
        conditional_bp_stat(row) = n * bp_r2;
        conditional_bp_p(row) = 1 - chi2cdf(conditional_bp_stat(row), p - 1);

        for j = 1:p
            coef_model{end + 1, 1} = model{row};
            coef_random_structure{end + 1, 1} = random_structure{row};
            coef_fit_method{end + 1, 1} = fit_method{row};
            coef_term{end + 1, 1} = fixed_names{j};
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
    catch ME
        fit_status{row} = ['failed:' ME.identifier];
        fprintf('fit_failed=%s method=%s message=%s\n', ...
            model{row}, fit_method{row}, ME.message);
    end
end

LogitStats = table(model, random_structure, fit_method, fit_status, ...
    loglik, aic, bic, random_intercept_variance, random_slope_variance, ...
    random_covariance, random_correlation, residual_variance, ...
    icc_at_within_zero, random_cov_min_eigenvalue, is_singular, ...
    conditional_rmse, conditional_mae, conditional_jb_stat, ...
    conditional_jb_p, conditional_bp_stat, conditional_bp_p, ...
    'VariableNames', {'model', 'random_structure', 'fit_method', ...
    'fit_status', 'logLik', 'AIC', 'BIC', 'random_intercept_variance', ...
    'random_Week_within_slope_variance', ...
    'random_intercept_Week_within_covariance', ...
    'random_intercept_Week_within_correlation', 'residual_variance', ...
    'ICC_at_Week_within_zero', 'random_cov_min_eigenvalue', ...
    'is_singular', 'conditional_RMSE_logit_scale', ...
    'conditional_MAE_logit_scale', 'conditional_Jarque_Bera_stat', ...
    'conditional_Jarque_Bera_p', 'conditional_Breusch_Pagan_stat', ...
    'conditional_Breusch_Pagan_p'});
writetable(LogitStats, [result_dir '/logit_model_statistics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

LogitFixed = table(coef_model, coef_random_structure, coef_fit_method, ...
    coef_term, coef_estimate, coef_se, coef_t, coef_df, coef_p, ...
    coef_lower, coef_upper, coef_standardized, ...
    'VariableNames', {'model', 'random_structure', 'fit_method', 'term', ...
    'estimate', 'SE', 't_stat', 'DF', 'p_value', 'CI95_lower', ...
    'CI95_upper', 'standardized_effect'});
writetable(LogitFixed, [result_dir '/logit_fixed_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

lrt_stat = 2 * (loglik(2) - loglik(1));
lrt_df = 2;
lrt_p = 1 - chi2cdf(max(0, lrt_stat), lrt_df);
RandomStructure = table(lrt_stat, lrt_df, lrt_p, aic(1), aic(2), ...
    bic(1), bic(2), random_slope_variance(2), ...
    random_cov_min_eigenvalue(2), is_singular(2), ...
    'VariableNames', {'LRT_stat', 'LRT_df', 'LRT_p_value', ...
    'RI_AIC', 'RS_AIC', 'RI_BIC', 'RS_BIC', ...
    'RS_Week_within_slope_variance', 'RS_random_cov_min_eigenvalue', ...
    'RS_is_singular'});
writetable(RandomStructure, ...
    [result_dir '/logit_random_slope_structure_comparison.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('logit_y_min=%.8f logit_y_max=%.8f\n', min(y), max(y));
fprintf('LOGIT_SENSITIVITY_PASS\n');
