clear;
clc;

data_file = '../../data/within_between_variables.csv';
result_dir = '../../results';
T = readtable(data_file);

y = T.Y;
group = T.patient_id;
n = numel(y);

fixed_spec = {'WB1_single_BMI'; 'WB2_within_quadratic_single_BMI'; ...
    'WB3_within_quadratic_BMI_decomposed'};
fixed_design = {
    [ones(n, 1), T.Week_within, T.Week_between, T.BMI_c];
    [ones(n, 1), T.Week_within, T.Week_within .^ 2, T.Week_between, T.BMI_c];
    [ones(n, 1), T.Week_within, T.Week_within .^ 2, T.Week_between, ...
        T.BMI_within, T.BMI_between]
    };
fixed_names = {
    {'Intercept', 'Week_within', 'Week_between', 'BMI_c'};
    {'Intercept', 'Week_within', 'Week_within2', 'Week_between', 'BMI_c'};
    {'Intercept', 'Week_within', 'Week_within2', 'Week_between', ...
        'BMI_within', 'BMI_between'}
    };

n_specs = numel(fixed_spec);
n_models = 2 * n_specs;
model_name = cell(n_models, 1);
fixed_structure = cell(n_models, 1);
random_structure = cell(n_models, 1);
fit_method = repmat({'ML'}, n_models, 1);
fit_status = repmat({'not_run'}, n_models, 1);
n_fixed = NaN(n_models, 1);
n_parameters = NaN(n_models, 1);
loglik = NaN(n_models, 1);
aic = NaN(n_models, 1);
bic = NaN(n_models, 1);
random_intercept_variance = NaN(n_models, 1);
random_slope_variance = NaN(n_models, 1);
random_intercept_slope_covariance = NaN(n_models, 1);
random_intercept_slope_correlation = NaN(n_models, 1);
residual_variance = NaN(n_models, 1);
icc_at_within_zero = NaN(n_models, 1);
random_cov_min_eigenvalue = NaN(n_models, 1);
is_singular = false(n_models, 1);
marginal_r2 = NaN(n_models, 1);
conditional_r2 = NaN(n_models, 1);
marginal_training_rmse = NaN(n_models, 1);
conditional_training_rmse = NaN(n_models, 1);
conditional_training_mae = NaN(n_models, 1);
conditional_jb_stat = NaN(n_models, 1);
conditional_jb_p = NaN(n_models, 1);
conditional_bp_stat = NaN(n_models, 1);
conditional_bp_p = NaN(n_models, 1);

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
cov_quantity = {};

context_model = cell(n_models, 1);
context_estimate = NaN(n_models, 1);
context_se = NaN(n_models, 1);
context_t = NaN(n_models, 1);
context_df = NaN(n_models, 1);
context_p = NaN(n_models, 1);
context_lower = NaN(n_models, 1);
context_upper = NaN(n_models, 1);

prediction_marginal = NaN(n, n_models);
prediction_conditional = NaN(n, n_models);

row = 0;
for random_type = 1:2
    for spec = 1:n_specs
        row = row + 1;
        X = fixed_design{spec};
        names = fixed_names{spec};
        if random_type == 1
            model_name{row} = ['WB_M3_RI_' fixed_spec{spec}];
            random_structure{row} = 'random_intercept_by_patient';
            Z = ones(n, 1);
            random_names = {{'Intercept'}};
            q_covariance = 1;
        else
            model_name{row} = ['WB_M4_RS_' fixed_spec{spec}];
            random_structure{row} = ...
                'correlated_random_intercept_Week_within_slope_by_patient';
            Z = [ones(n, 1), T.Week_within];
            random_names = {{'Intercept', 'Week_within'}};
            q_covariance = 3;
        end
        fixed_structure{row} = fixed_spec{spec};
        context_model{row} = model_name{row};
        fprintf('fitting=%s\n', model_name{row});

        try
            lme = fitlmematrix(X, y, Z, group, ...
                'FitMethod', 'ML', ...
                'FixedEffectPredictors', names, ...
                'RandomEffectPredictors', random_names, ...
                'RandomEffectGroups', {'Patient'});
            [beta, ~, beta_stats] = fixedEffects(lme);
            [psi, mse] = covarianceParameters(lme);
            G = psi{1};
            fixed_covariance = lme.CoefficientCovariance;
            conditional_fit = fitted(lme);
            marginal_fit = X * beta;
            conditional_residual = y - conditional_fit;

            p = size(X, 2);
            k = p + q_covariance + 1;
            fit_status{row} = 'fit_completed_finite_parameters';
            n_fixed(row) = p;
            n_parameters(row) = k;
            loglik(row) = lme.LogLikelihood;
            aic(row) = -2 * loglik(row) + 2 * k;
            bic(row) = -2 * loglik(row) + log(n) * k;
            random_intercept_variance(row) = G(1, 1);
            residual_variance(row) = mse;
            icc_at_within_zero(row) = G(1, 1) / (G(1, 1) + mse);
            if random_type == 1
                observation_random_variance = repmat(G(1, 1), n, 1);
            else
                random_slope_variance(row) = G(2, 2);
                random_intercept_slope_covariance(row) = G(1, 2);
                random_intercept_slope_correlation(row) = ...
                    G(1, 2) / sqrt(G(1, 1) * G(2, 2));
                observation_random_variance = G(1, 1) + ...
                    2 .* T.Week_within .* G(1, 2) + ...
                    (T.Week_within .^ 2) .* G(2, 2);
            end
            random_eigenvalues = eig(G);
            random_cov_min_eigenvalue(row) = min(random_eigenvalues);
            if random_cov_min_eigenvalue(row) < 1e-8
                is_singular(row) = true;
            end
            if ~all(isfinite(G(:))) || ~isfinite(mse)
                fit_status{row} = 'fit_completed_nonfinite_covariance';
            end

            fixed_variance = var(marginal_fit);
            average_random_variance = mean(observation_random_variance);
            total_variance = fixed_variance + average_random_variance + mse;
            marginal_r2(row) = fixed_variance / total_variance;
            conditional_r2(row) = ...
                (fixed_variance + average_random_variance) / total_variance;
            marginal_training_rmse(row) = sqrt(mean((y - marginal_fit) .^ 2));
            conditional_training_rmse(row) = ...
                sqrt(mean(conditional_residual .^ 2));
            conditional_training_mae(row) = mean(abs(conditional_residual));
            [~, conditional_jb_p(row), conditional_jb_stat(row)] = ...
                jbtest(conditional_residual);
            bp_model = fitlm(X(:, 2:end), conditional_residual .^ 2);
            bp_response = conditional_residual .^ 2;
            bp_sst = sum((bp_response - mean(bp_response)) .^ 2);
            bp_r2 = 1 - sum(bp_model.Residuals.Raw .^ 2) / bp_sst;
            conditional_bp_stat(row) = n * bp_r2;
            conditional_bp_p(row) = ...
                1 - chi2cdf(conditional_bp_stat(row), p - 1);

            prediction_marginal(:, row) = marginal_fit;
            prediction_conditional(:, row) = conditional_fit;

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

            components = names(1:min(2, size(G, 1)));
            for ga = 1:size(G, 1)
                for gb = ga:size(G, 1)
                    cov_model{end + 1, 1} = model_name{row};
                    cov_component_1{end + 1, 1} = components{ga};
                    cov_component_2{end + 1, 1} = components{gb};
                    cov_value(end + 1, 1) = G(ga, gb);
                    cov_quantity{end + 1, 1} = 'covariance';
                end
            end
            if size(G, 1) == 2
                cov_model{end + 1, 1} = model_name{row};
                cov_component_1{end + 1, 1} = 'Intercept';
                cov_component_2{end + 1, 1} = 'Week_within';
                cov_value(end + 1, 1) = random_intercept_slope_correlation(row);
                cov_quantity{end + 1, 1} = 'correlation';
            end
            cov_model{end + 1, 1} = model_name{row};
            cov_component_1{end + 1, 1} = 'Residual';
            cov_component_2{end + 1, 1} = 'Residual';
            cov_value(end + 1, 1) = mse;
            cov_quantity{end + 1, 1} = 'variance';

            within_index = find(strcmp(names, 'Week_within'));
            between_index = find(strcmp(names, 'Week_between'));
            contrast = zeros(p, 1);
            contrast(within_index) = -1;
            contrast(between_index) = 1;
            context_estimate(row) = contrast' * beta;
            context_se(row) = sqrt(contrast' * fixed_covariance * contrast);
            context_t(row) = context_estimate(row) / context_se(row);
            context_df(row) = beta_stats.DF(1);
            context_p(row) = 2 * ...
                (1 - tcdf(abs(context_t(row)), context_df(row)));
            tcrit = tinv(0.975, context_df(row));
            context_lower(row) = context_estimate(row) - tcrit * context_se(row);
            context_upper(row) = context_estimate(row) + tcrit * context_se(row);

            writematrix(fixed_covariance, ...
                [result_dir '/fixed_covariance_' model_name{row} '.csv']);
            writematrix(G, ...
                [result_dir '/random_covariance_' model_name{row} '.csv']);
        catch ME
            fit_status{row} = ['failed:' ME.identifier];
            fprintf('fit_failed=%s message=%s\n', model_name{row}, ME.message);
        end
    end
end

ModelComparison = table(model_name, fixed_structure, random_structure, ...
    fit_method, fit_status, n_fixed, n_parameters, loglik, aic, bic, ...
    random_intercept_variance, random_slope_variance, ...
    random_intercept_slope_covariance, random_intercept_slope_correlation, ...
    residual_variance, icc_at_within_zero, random_cov_min_eigenvalue, ...
    is_singular, marginal_r2, conditional_r2, marginal_training_rmse, ...
    conditional_training_rmse, conditional_training_mae, ...
    conditional_jb_stat, conditional_jb_p, conditional_bp_stat, conditional_bp_p, ...
    'VariableNames', {'model', 'fixed_structure', 'random_structure', ...
    'fit_method', 'fit_status', 'n_fixed_effects', 'n_parameters', ...
    'logLik', 'AIC', 'BIC', 'random_intercept_variance', ...
    'random_Week_within_slope_variance', ...
    'random_intercept_Week_within_covariance', ...
    'random_intercept_Week_within_correlation', 'residual_variance', ...
    'ICC_at_Week_within_zero', 'random_cov_min_eigenvalue', 'is_singular', ...
    'marginal_R2', 'conditional_R2', 'marginal_training_RMSE', ...
    'conditional_training_RMSE', 'conditional_training_MAE', ...
    'conditional_Jarque_Bera_stat', 'conditional_Jarque_Bera_p', ...
    'conditional_Breusch_Pagan_stat', 'conditional_Breusch_Pagan_p'});
writetable(ModelComparison, [result_dir '/within_between_model_comparison.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

FixedEffects = table(coef_model, coef_term, coef_estimate, coef_se, coef_t, ...
    coef_df, coef_p, coef_lower, coef_upper, coef_standardized, ...
    'VariableNames', {'model', 'term', 'estimate', 'SE', 't_stat', 'DF', ...
    'p_value', 'CI95_lower', 'CI95_upper', 'standardized_effect'});
writetable(FixedEffects, [result_dir '/within_between_fixed_effects.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

RandomCovariance = table(cov_model, cov_component_1, cov_component_2, ...
    cov_value, cov_quantity, ...
    'VariableNames', {'model', 'component_1', 'component_2', 'value', 'quantity'});
writetable(RandomCovariance, [result_dir '/within_between_random_covariance.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

ContextualEffects = table(context_model, context_estimate, context_se, ...
    context_t, context_df, context_p, context_lower, context_upper, ...
    'VariableNames', {'model', 'contextual_effect_beta_between_minus_beta_within', ...
    'SE', 't_stat', 'DF', 'p_value', 'CI95_lower', 'CI95_upper'});
writetable(ContextualEffects, [result_dir '/contextual_effect_test.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

lrt_fixed_structure = fixed_spec;
lrt_ri_model = model_name(1:n_specs);
lrt_rs_model = model_name((n_specs + 1):(2 * n_specs));
lrt_stat = NaN(n_specs, 1);
lrt_df = repmat(2, n_specs, 1);
lrt_p = NaN(n_specs, 1);
ri_aic = NaN(n_specs, 1);
rs_aic = NaN(n_specs, 1);
ri_bic = NaN(n_specs, 1);
rs_bic = NaN(n_specs, 1);
rs_slope_variance = NaN(n_specs, 1);
rs_min_eigenvalue = NaN(n_specs, 1);
rs_singular = false(n_specs, 1);
for spec = 1:n_specs
    ri_row = spec;
    rs_row = n_specs + spec;
    lrt_stat(spec) = 2 * (loglik(rs_row) - loglik(ri_row));
    lrt_p(spec) = 1 - chi2cdf(max(0, lrt_stat(spec)), 2);
    ri_aic(spec) = aic(ri_row);
    rs_aic(spec) = aic(rs_row);
    ri_bic(spec) = bic(ri_row);
    rs_bic(spec) = bic(rs_row);
    rs_slope_variance(spec) = random_slope_variance(rs_row);
    rs_min_eigenvalue(spec) = random_cov_min_eigenvalue(rs_row);
    rs_singular(spec) = is_singular(rs_row);
end
RandomSlopeComparison = table(lrt_fixed_structure, lrt_ri_model, lrt_rs_model, ...
    lrt_stat, lrt_df, lrt_p, ri_aic, rs_aic, ri_bic, rs_bic, ...
    rs_slope_variance, rs_min_eigenvalue, rs_singular, ...
    'VariableNames', {'fixed_structure', 'random_intercept_model', ...
    'random_slope_model', 'LRT_stat', 'LRT_df', 'LRT_p_value', ...
    'RI_AIC', 'RS_AIC', 'RI_BIC', 'RS_BIC', ...
    'RS_Week_within_slope_variance', 'RS_random_cov_min_eigenvalue', ...
    'RS_is_singular'});
writetable(RandomSlopeComparison, ...
    [result_dir '/random_slope_structure_comparison.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

PredictionTable = table(T.patient_id, T.draw_id, y, ...
    prediction_marginal(:, 1), prediction_conditional(:, 1), ...
    prediction_marginal(:, 2), prediction_conditional(:, 2), ...
    prediction_marginal(:, 3), prediction_conditional(:, 3), ...
    prediction_marginal(:, 4), prediction_conditional(:, 4), ...
    prediction_marginal(:, 5), prediction_conditional(:, 5), ...
    prediction_marginal(:, 6), prediction_conditional(:, 6), ...
    'VariableNames', {'patient_id', 'draw_id', 'observed_Y', ...
    'WB1_RI_marginal', 'WB1_RI_conditional', ...
    'WB2_RI_marginal', 'WB2_RI_conditional', ...
    'WB3_RI_marginal', 'WB3_RI_conditional', ...
    'WB1_RS_marginal', 'WB1_RS_conditional', ...
    'WB2_RS_marginal', 'WB2_RS_conditional', ...
    'WB3_RS_marginal', 'WB3_RS_conditional'});
writetable(PredictionTable, [result_dir '/within_between_predictions.csv']);

fprintf('WB_MODELS_ML_PASS\n');
