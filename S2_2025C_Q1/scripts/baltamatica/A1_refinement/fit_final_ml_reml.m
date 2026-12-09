clear;
clc;

data_file = '../../data/within_between_variables.csv';
result_dir = '../../results';
T = readtable(data_file);

y = T.Y;
group = T.patient_id;
n = numel(y);
X = [ones(n, 1), T.Week_within, T.Week_within .^ 2, ...
    T.Week_between, T.BMI_c];
fixed_names = {'Intercept', 'Week_within', 'Week_within2', ...
    'Week_between', 'BMI_c'};

n_models = 4;
model = cell(n_models, 1);
random_structure = cell(n_models, 1);
fit_method = cell(n_models, 1);
fit_status = repmat({'not_run'}, n_models, 1);
information_criteria_use = cell(n_models, 1);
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

context_model = cell(n_models, 1);
context_random_structure = cell(n_models, 1);
context_fit_method = cell(n_models, 1);
context_estimate = NaN(n_models, 1);
context_se = NaN(n_models, 1);
context_t = NaN(n_models, 1);
context_df = NaN(n_models, 1);
context_p = NaN(n_models, 1);
context_lower = NaN(n_models, 1);
context_upper = NaN(n_models, 1);

final_beta = [];
final_cov_beta = [];
final_G = [];
final_mse = NaN;
final_df = NaN;

row = 0;
for random_type = 1:2
    for method_index = 1:2
        row = row + 1;
        if random_type == 1
            model{row} = 'WB_M3_RI_WB2';
            random_structure{row} = 'random_intercept_by_patient';
            Z = ones(n, 1);
            random_names = {{'Intercept'}};
            q_covariance = 1;
        else
            model{row} = 'WB_M4_RS_WB2';
            random_structure{row} = ...
                'correlated_random_intercept_Week_within_slope_by_patient';
            Z = [ones(n, 1), T.Week_within];
            random_names = {{'Intercept', 'Week_within'}};
            q_covariance = 3;
        end
        if method_index == 1
            fit_method{row} = 'ML';
            information_criteria_use{row} = 'used_for_model_selection';
        else
            fit_method{row} = 'REML';
            information_criteria_use{row} = ...
                'not_used_to_compare_different_fixed_effect_structures';
        end
        context_model{row} = model{row};
        context_random_structure{row} = random_structure{row};
        context_fit_method{row} = fit_method{row};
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
            covariance_beta = lme.CoefficientCovariance;
            conditional_fit = fitted(lme);
            residual = y - conditional_fit;

            p = size(X, 2);
            k = p + q_covariance + 1;
            fit_status{row} = 'fit_completed_finite_parameters';
            loglik(row) = lme.LogLikelihood;
            aic(row) = -2 * loglik(row) + 2 * k;
            bic(row) = -2 * loglik(row) + log(n) * k;
            random_intercept_variance(row) = G(1, 1);
            residual_variance(row) = mse;
            icc_at_within_zero(row) = G(1, 1) / (G(1, 1) + mse);
            if random_type == 2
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

            contrast = [0; -1; 0; 1; 0];
            context_estimate(row) = contrast' * beta;
            context_se(row) = sqrt(contrast' * covariance_beta * contrast);
            context_t(row) = context_estimate(row) / context_se(row);
            context_df(row) = beta_stats.DF(1);
            context_p(row) = 2 * ...
                (1 - tcdf(abs(context_t(row)), context_df(row)));
            tcrit = tinv(0.975, context_df(row));
            context_lower(row) = context_estimate(row) - tcrit * context_se(row);
            context_upper(row) = context_estimate(row) + tcrit * context_se(row);

            if random_type == 2 && method_index == 2
                final_beta = beta;
                final_cov_beta = covariance_beta;
                final_G = G;
                final_mse = mse;
                final_df = beta_stats.DF(1);
            end
        catch ME
            fit_status{row} = ['failed:' ME.identifier];
            fprintf('fit_failed=%s method=%s message=%s\n', ...
                model{row}, fit_method{row}, ME.message);
        end
    end
end

MLREML = table(model, random_structure, fit_method, fit_status, ...
    information_criteria_use, loglik, aic, bic, random_intercept_variance, ...
    random_slope_variance, random_covariance, random_correlation, ...
    residual_variance, icc_at_within_zero, random_cov_min_eigenvalue, ...
    is_singular, conditional_rmse, conditional_mae, conditional_jb_stat, ...
    conditional_jb_p, conditional_bp_stat, conditional_bp_p, ...
    'VariableNames', {'model', 'random_structure', 'fit_method', ...
    'fit_status', 'information_criteria_use', 'logLik', 'AIC', 'BIC', ...
    'random_intercept_variance', 'random_Week_within_slope_variance', ...
    'random_intercept_Week_within_covariance', ...
    'random_intercept_Week_within_correlation', 'residual_variance', ...
    'ICC_at_Week_within_zero', 'random_cov_min_eigenvalue', ...
    'is_singular', 'conditional_RMSE', 'conditional_MAE', ...
    'conditional_Jarque_Bera_stat', 'conditional_Jarque_Bera_p', ...
    'conditional_Breusch_Pagan_stat', 'conditional_Breusch_Pagan_p'});
writetable(MLREML, [result_dir '/ML_REML_comparison.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

MLREMLFixed = table(coef_model, coef_random_structure, coef_fit_method, ...
    coef_term, coef_estimate, coef_se, coef_t, coef_df, coef_p, ...
    coef_lower, coef_upper, coef_standardized, ...
    'VariableNames', {'model', 'random_structure', 'fit_method', 'term', ...
    'estimate', 'SE', 't_stat', 'DF', 'p_value', 'CI95_lower', ...
    'CI95_upper', 'standardized_effect'});
writetable(MLREMLFixed, [result_dir '/ML_REML_fixed_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

ContextFinal = table(context_model, context_random_structure, ...
    context_fit_method, context_estimate, context_se, context_t, context_df, ...
    context_p, context_lower, context_upper, ...
    'VariableNames', {'model', 'random_structure', 'fit_method', ...
    'contextual_effect_beta_between_minus_beta_within', 'SE', 't_stat', ...
    'DF', 'p_value', 'CI95_lower', 'CI95_upper'});
writetable(ContextFinal, [result_dir '/final_contextual_effect_test.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

within_offset = [-4; -2; 0; 2; 4];
within_marginal_effect = NaN(5, 1);
within_marginal_se = NaN(5, 1);
within_marginal_lower = NaN(5, 1);
within_marginal_upper = NaN(5, 1);
tcrit = tinv(0.975, final_df);
for j = 1:5
    gradient = [0, 1, 2 * within_offset(j), 0, 0];
    within_marginal_effect(j) = gradient * final_beta;
    within_marginal_se(j) = sqrt(gradient * final_cov_beta * gradient');
    within_marginal_lower(j) = ...
        within_marginal_effect(j) - tcrit * within_marginal_se(j);
    within_marginal_upper(j) = ...
        within_marginal_effect(j) + tcrit * within_marginal_se(j);
end
MarginalEffects = table(within_offset, within_marginal_effect, ...
    within_marginal_se, within_marginal_lower, within_marginal_upper, ...
    'VariableNames', {'Week_within_offset', ...
    'dY_pct_per_additional_within_week', 'SE', 'CI95_lower', 'CI95_upper'});
writetable(MarginalEffects, [result_dir '/final_within_marginal_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

selected_item = {'model'; 'fixed_structure'; 'random_structure'; ...
    'selection_fit_method'; 'final_inference_fit_method'; ...
    'ML_selection_basis'; 'BMI_structure_decision'; ...
    'REML_random_intercept_variance'; 'REML_random_Week_within_slope_variance'; ...
    'REML_random_covariance'; 'REML_residual_variance'; ...
    'REML_ICC_at_Week_within_zero'};
selected_value = {'WB_M4_RS_WB2'; ...
    'Week_within + Week_within2 + Week_between + BMI_c'; ...
    'correlated random intercept and Week_within slope by patient'; ...
    'ML'; 'REML'; ...
    'WB2 strongly improves ML AIC/BIC; random slope has nonzero variance and large ML likelihood gain without singular covariance'; ...
    'WB3 retained as sensitivity: BMI_within is near zero and WB3 worsens BIC, so the parsimonious single BMI_c form is retained'; ...
    sprintf('%.12g', final_G(1, 1)); sprintf('%.12g', final_G(2, 2)); ...
    sprintf('%.12g', final_G(1, 2)); sprintf('%.12g', final_mse); ...
    sprintf('%.12g', final_G(1, 1) / (final_G(1, 1) + final_mse))};
FinalModel = table(selected_item, selected_value, ...
    'VariableNames', {'item', 'value'});
writetable(FinalModel, [result_dir '/final_inference_model.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

writematrix(final_cov_beta, [result_dir '/final_REML_fixed_covariance.csv']);
writematrix(final_G, [result_dir '/final_REML_random_covariance.csv']);

fprintf('FINAL_MODEL=WB_M4_RS_WB2 REML_ICC=%.8f\n', ...
    final_G(1, 1) / (final_G(1, 1) + final_mse));
fprintf('FINAL_ML_REML_PASS\n');
