clear;
clc;

data_file = '../../02_clean_data/q1_main_draw_level.csv';
result_dir = '../../05_results';

T = readtable(data_file);
y = T.y_pct;
week_mean = mean(T.week);
bmi_mean = mean(T.bmi);
week_c = T.week - week_mean;
bmi_c = T.bmi - bmi_mean;
n = numel(y);

model_names = {
    'M1_OLS_linear';
    'M2_OLS_week2';
    'M2_OLS_interaction';
    'M2_OLS_week2_interaction'
    };
designs = {
    [week_c, bmi_c];
    [week_c, bmi_c, week_c .^ 2];
    [week_c, bmi_c, week_c .* bmi_c];
    [week_c, bmi_c, week_c .^ 2, week_c .* bmi_c]
    };
term_names = {
    {'Intercept'; 'Week_c'; 'BMI_c'};
    {'Intercept'; 'Week_c'; 'BMI_c'; 'Week_c2'};
    {'Intercept'; 'Week_c'; 'BMI_c'; 'Week_c_x_BMI_c'};
    {'Intercept'; 'Week_c'; 'BMI_c'; 'Week_c2'; 'Week_c_x_BMI_c'}
    };

n_models = numel(model_names);
aic = NaN(n_models, 1);
bic = NaN(n_models, 1);
loglik = NaN(n_models, 1);
r2 = NaN(n_models, 1);
adj_r2 = NaN(n_models, 1);
rmse_training = NaN(n_models, 1);
rmse_residual_scale = NaN(n_models, 1);
mae_training = NaN(n_models, 1);
jb_stat = NaN(n_models, 1);
jb_p = NaN(n_models, 1);
bp_stat = NaN(n_models, 1);
bp_p = NaN(n_models, 1);
condition_number = NaN(n_models, 1);
max_cooks_distance = NaN(n_models, 1);
cooks_gt_4_over_n = NaN(n_models, 1);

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

prediction_matrix = NaN(n, n_models);
residual_matrix = NaN(n, n_models);

for m = 1:n_models
    X = designs{m};
    mdl = fitlm(X, y);
    beta = mdl.Coefficients.Estimate;
    ci = coefCI(mdl);
    residual = mdl.Residuals.Raw;
    fitted_value = predict(mdl, X);
    prediction_matrix(:, m) = fitted_value;
    residual_matrix(:, m) = residual;

    p = size(X, 2) + 1;
    sse = sum(residual .^ 2);
    sst = sum((y - mean(y)) .^ 2);
    loglik(m) = mdl.LogLikelihood;
    aic(m) = mdl.ModelCriterion.AIC;
    bic(m) = mdl.ModelCriterion.BIC;
    r2(m) = 1 - sse / sst;
    adj_r2(m) = 1 - (1 - r2(m)) * (n - 1) / (n - p);
    rmse_training(m) = sqrt(mean(residual .^ 2));
    rmse_residual_scale(m) = sqrt(sse / (n - p));
    mae_training(m) = mean(abs(residual));

    [~, jb_p(m), jb_stat(m)] = jbtest(residual);
    bp_model = fitlm(X, residual .^ 2);
    bp_residual = bp_model.Residuals.Raw;
    bp_sst = sum(((residual .^ 2) - mean(residual .^ 2)) .^ 2);
    bp_r2 = 1 - sum(bp_residual .^ 2) / bp_sst;
    bp_stat(m) = n * bp_r2;
    bp_p(m) = 1 - chi2cdf(bp_stat(m), size(X, 2));

    Xz = ones(n, size(X, 2) + 1);
    for j = 1:size(X, 2)
        sx = std(X(:, j));
        if sx > 0
            Xz(:, j + 1) = (X(:, j) - mean(X(:, j))) ./ sx;
        else
            Xz(:, j + 1) = X(:, j);
        end
    end
    condition_number(m) = cond(Xz);

    Xfull = [ones(n, 1), X];
    xtx_inv = pinv(Xfull' * Xfull);
    leverage = sum((Xfull * xtx_inv) .* Xfull, 2);
    mse = sum(residual .^ 2) / (n - p);
    cooks = (residual .^ 2 ./ (p * mse)) .* ...
        (leverage ./ ((1 - leverage) .^ 2));
    max_cooks_distance(m) = max(cooks);
    cooks_gt_4_over_n(m) = sum(cooks > 4 / n);

    beta_standardized = NaN(p, 1);
    for j = 2:p
        beta_standardized(j) = beta(j) * std(X(:, j - 1)) / std(y);
    end

    names = term_names{m};
    for j = 1:p
        coef_model{end + 1, 1} = model_names{m};
        coef_term{end + 1, 1} = names{j};
        coef_estimate(end + 1, 1) = beta(j);
        coef_se(end + 1, 1) = mdl.Coefficients.SE(j);
        coef_t(end + 1, 1) = mdl.Coefficients.tStat(j);
        coef_df(end + 1, 1) = mdl.DFE;
        coef_p(end + 1, 1) = mdl.Coefficients.pValue(j);
        coef_lower(end + 1, 1) = ci(j, 1);
        coef_upper(end + 1, 1) = ci(j, 2);
        coef_standardized(end + 1, 1) = beta_standardized(j);
    end
end

OLSModelTable = table(model_names, repmat({'independent_errors'}, n_models, 1), ...
    aic, bic, loglik, r2, adj_r2, rmse_training, rmse_residual_scale, ...
    mae_training, jb_stat, jb_p, bp_stat, bp_p, condition_number, ...
    max_cooks_distance, cooks_gt_4_over_n, ...
    'VariableNames', {'model', 'covariance_structure', 'AIC', 'BIC', ...
    'logLik', 'R2', 'adjusted_R2', 'training_RMSE', 'residual_scale_RMSE', ...
    'training_MAE', 'Jarque_Bera_stat', 'Jarque_Bera_p', ...
    'Breusch_Pagan_stat', 'Breusch_Pagan_p', 'condition_number', ...
    'max_Cooks_distance', 'n_Cooks_gt_4_over_n'});
writetable(OLSModelTable, [result_dir '/ols_model_statistics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

OLSCoefTable = table(coef_model, coef_term, coef_estimate, coef_se, coef_t, ...
    coef_df, coef_p, coef_lower, coef_upper, coef_standardized, ...
    'VariableNames', {'model', 'term', 'estimate', 'SE', 't_stat', 'DF', ...
    'p_value', 'CI95_lower', 'CI95_upper', 'standardized_effect'});
writetable(OLSCoefTable, [result_dir '/ols_coefficients.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

M1_X = designs{1};
predictor = {'Week_c'; 'BMI_c'};
R = corr(M1_X, 'Type', 'Pearson');
vif = diag(pinv(R));
VIFTable = table(predictor, vif, ...
    'VariableNames', {'predictor', 'VIF'});
writetable(VIFTable, [result_dir '/m1_vif.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

PredictionTable = table(T.draw_id, T.woman_id, y, ...
    prediction_matrix(:, 1), residual_matrix(:, 1), ...
    prediction_matrix(:, 2), residual_matrix(:, 2), ...
    prediction_matrix(:, 3), residual_matrix(:, 3), ...
    prediction_matrix(:, 4), residual_matrix(:, 4), ...
    'VariableNames', {'draw_id', 'woman_id', 'observed_y_pct', ...
    'M1_fitted', 'M1_residual', 'M2_week2_fitted', 'M2_week2_residual', ...
    'M2_interaction_fitted', 'M2_interaction_residual', ...
    'M2_both_fitted', 'M2_both_residual'});
writetable(PredictionTable, [result_dir '/ols_predictions_residuals.csv']);

constant = {'week_mean'; 'bmi_mean'; 'y_unit_multiplier'};
value = [week_mean; bmi_mean; 100];
unit = {'weeks'; 'kg_per_m2'; 'percentage_points_per_proportion'};
CenteringTable = table(constant, value, unit, ...
    'VariableNames', {'constant', 'value', 'unit'});
writetable(CenteringTable, [result_dir '/centering_constants.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('M1_AIC=%.8f BIC=%.8f adjusted_R2=%.8f\n', aic(1), bic(1), adj_r2(1));
fprintf('best_OLS_AIC_model=%s\n', model_names{find(aic == min(aic), 1)});
fprintf('best_OLS_BIC_model=%s\n', model_names{find(bic == min(bic), 1)});
fprintf('OLS_MODELS_PASS\n');
