clear;
clc;

data_file = '../../02_clean_data/q1_main_draw_level.csv';
result_dir = '../../05_results';
T = readtable(data_file);

y = T.y_pct;
woman = T.woman_id;
n = numel(y);
woman_ids = unique(woman);
n_women = numel(woman_ids);
kfold = 5;
seed = 20250904;

% Group folds are assigned once at the woman level. All records from a woman
% therefore remain together in either training or validation data.
rng(seed);
woman_order = woman_ids(randperm(n_women));
woman_fold = zeros(n_women, 1);
for j = 1:n_women
    original_position = find(woman_ids == woman_order(j));
    woman_fold(original_position) = mod(j - 1, kfold) + 1;
end

record_group_fold = zeros(n, 1);
for j = 1:n_women
    record_group_fold(woman == woman_ids(j)) = woman_fold(j);
end

FoldAssignment = table(woman_ids, woman_fold, ...
    'VariableNames', {'woman_id', 'group_cv_fold'});
writetable(FoldAssignment, [result_dir '/group_cv_folds.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

model_names = {'M1_OLS_linear'; 'M2_OLS_week2'; 'M2_OLS_interaction'; ...
    'M2_OLS_week2_interaction'; 'M3_RI_week2'; 'M4_RS_week2'};
n_models = numel(model_names);

metric_model = cell(n_models * kfold, 1);
metric_scheme = repmat({'group_5fold'}, n_models * kfold, 1);
metric_fold = NaN(n_models * kfold, 1);
metric_train_women = NaN(n_models * kfold, 1);
metric_test_women = NaN(n_models * kfold, 1);
metric_train_records = NaN(n_models * kfold, 1);
metric_test_records = NaN(n_models * kfold, 1);
metric_rmse = NaN(n_models * kfold, 1);
metric_mae = NaN(n_models * kfold, 1);
metric_r2 = NaN(n_models * kfold, 1);
metric_status = repmat({'not_run'}, n_models * kfold, 1);

prediction_model = cell(n * n_models, 1);
prediction_scheme = repmat({'group_5fold'}, n * n_models, 1);
prediction_row = NaN(n * n_models, 1);
prediction_woman = NaN(n * n_models, 1);
prediction_fold = NaN(n * n_models, 1);
prediction_observed = NaN(n * n_models, 1);
prediction_value = NaN(n * n_models, 1);

pooled_prediction = NaN(n, n_models);

for fold = 1:kfold
    test_index = (record_group_fold == fold);
    train_index = ~test_index;
    y_train = y(train_index);
    y_test = y(test_index);
    woman_train = woman(train_index);
    woman_test = woman(test_index);
    week_mean = mean(T.week(train_index));
    bmi_mean = mean(T.bmi(train_index));
    train_week_c = T.week(train_index) - week_mean;
    test_week_c = T.week(test_index) - week_mean;
    train_bmi_c = T.bmi(train_index) - bmi_mean;
    test_bmi_c = T.bmi(test_index) - bmi_mean;

    X_train_all = {
        [ones(sum(train_index), 1), train_week_c, train_bmi_c];
        [ones(sum(train_index), 1), train_week_c, train_bmi_c, train_week_c .^ 2];
        [ones(sum(train_index), 1), train_week_c, train_bmi_c, train_week_c .* train_bmi_c];
        [ones(sum(train_index), 1), train_week_c, train_bmi_c, train_week_c .^ 2, train_week_c .* train_bmi_c]
        };
    X_test_all = {
        [ones(sum(test_index), 1), test_week_c, test_bmi_c];
        [ones(sum(test_index), 1), test_week_c, test_bmi_c, test_week_c .^ 2];
        [ones(sum(test_index), 1), test_week_c, test_bmi_c, test_week_c .* test_bmi_c];
        [ones(sum(test_index), 1), test_week_c, test_bmi_c, test_week_c .^ 2, test_week_c .* test_bmi_c]
        };

    for model_index = 1:n_models
        metric_row = (model_index - 1) * kfold + fold;
        metric_model{metric_row} = model_names{model_index};
        metric_fold(metric_row) = fold;
        metric_train_women(metric_row) = numel(unique(woman_train));
        metric_test_women(metric_row) = numel(unique(woman_test));
        metric_train_records(metric_row) = sum(train_index);
        metric_test_records(metric_row) = sum(test_index);
        fprintf('group_cv model=%s fold=%d\n', model_names{model_index}, fold);

        try
            if model_index <= 4
                X_train = X_train_all{model_index};
                X_test = X_test_all{model_index};
                beta = X_train \ y_train;
                test_prediction = X_test * beta;
            elseif model_index == 5
                X_train = X_train_all{2};
                X_test = X_test_all{2};
                Z_train = ones(sum(train_index), 1);
                lme = fitlmematrix(X_train, y_train, Z_train, woman_train, ...
                    'FitMethod', 'ML', ...
                    'FixedEffectPredictors', {'Intercept', 'Week_c', 'BMI_c', 'Week_c2'}, ...
                    'RandomEffectPredictors', {{'Intercept'}}, ...
                    'RandomEffectGroups', {'Woman'});
                beta = fixedEffects(lme);
                test_prediction = X_test * beta;
            else
                X_train = X_train_all{2};
                X_test = X_test_all{2};
                Z_train = [ones(sum(train_index), 1), train_week_c];
                lme = fitlmematrix(X_train, y_train, Z_train, woman_train, ...
                    'FitMethod', 'ML', ...
                    'FixedEffectPredictors', {'Intercept', 'Week_c', 'BMI_c', 'Week_c2'}, ...
                    'RandomEffectPredictors', {{'Intercept', 'Week_c'}}, ...
                    'RandomEffectGroups', {'Woman'});
                beta = fixedEffects(lme);
                test_prediction = X_test * beta;
            end

            residual = y_test - test_prediction;
            metric_rmse(metric_row) = sqrt(mean(residual .^ 2));
            metric_mae(metric_row) = mean(abs(residual));
            test_sst = sum((y_test - mean(y_test)) .^ 2);
            metric_r2(metric_row) = 1 - sum(residual .^ 2) / test_sst;
            metric_status{metric_row} = 'fit_completed';
            pooled_prediction(test_index, model_index) = test_prediction;
        catch ME
            metric_status{metric_row} = ['failed:' ME.identifier];
            fprintf('group_cv_failed model=%s fold=%d message=%s\n', ...
                model_names{model_index}, fold, ME.message);
        end
    end
end

prediction_counter = 0;
for model_index = 1:n_models
    for row_index = 1:n
        prediction_counter = prediction_counter + 1;
        prediction_model{prediction_counter} = model_names{model_index};
        prediction_row(prediction_counter) = row_index;
        prediction_woman(prediction_counter) = woman(row_index);
        prediction_fold(prediction_counter) = record_group_fold(row_index);
        prediction_observed(prediction_counter) = y(row_index);
        prediction_value(prediction_counter) = pooled_prediction(row_index, model_index);
    end
end

FoldMetrics = table(metric_model, metric_scheme, metric_fold, ...
    metric_train_women, metric_test_women, metric_train_records, ...
    metric_test_records, metric_rmse, metric_mae, metric_r2, metric_status, ...
    'VariableNames', {'model', 'validation_scheme', 'fold', 'train_women', ...
    'test_women', 'train_records', 'test_records', 'RMSE', 'MAE', 'R2', 'status'});
writetable(FoldMetrics, [result_dir '/cv_fold_metrics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

PredictionTable = table(prediction_model, prediction_scheme, prediction_row, ...
    prediction_woman, prediction_fold, prediction_observed, prediction_value, ...
    'VariableNames', {'model', 'validation_scheme', 'row_id', 'woman_id', ...
    'fold', 'observed_Y_pct', 'predicted_Y_pct'});
writetable(PredictionTable, [result_dir '/cv_predictions.csv']);

summary_model = model_names;
summary_scheme = repmat({'group_5fold'}, n_models, 1);
summary_rmse_pooled = NaN(n_models, 1);
summary_mae_pooled = NaN(n_models, 1);
summary_r2_pooled = NaN(n_models, 1);
summary_rmse_fold_mean = NaN(n_models, 1);
summary_rmse_fold_sd = NaN(n_models, 1);
summary_mae_fold_mean = NaN(n_models, 1);
summary_mae_fold_sd = NaN(n_models, 1);
summary_successful_folds = NaN(n_models, 1);
for model_index = 1:n_models
    residual = y - pooled_prediction(:, model_index);
    complete = isfinite(residual);
    summary_rmse_pooled(model_index) = sqrt(mean(residual(complete) .^ 2));
    summary_mae_pooled(model_index) = mean(abs(residual(complete)));
    summary_r2_pooled(model_index) = 1 - sum(residual(complete) .^ 2) / ...
        sum((y(complete) - mean(y(complete))) .^ 2);
    rows = ((model_index - 1) * kfold + 1):(model_index * kfold);
    valid_rows = isfinite(metric_rmse(rows));
    fold_rmse_values = metric_rmse(rows);
    fold_mae_values = metric_mae(rows);
    summary_rmse_fold_mean(model_index) = mean(fold_rmse_values(valid_rows));
    summary_rmse_fold_sd(model_index) = std(fold_rmse_values(valid_rows));
    summary_mae_fold_mean(model_index) = mean(fold_mae_values(valid_rows));
    summary_mae_fold_sd(model_index) = std(fold_mae_values(valid_rows));
    summary_successful_folds(model_index) = sum(valid_rows);
end

CVSummary = table(summary_model, summary_scheme, summary_rmse_pooled, ...
    summary_mae_pooled, summary_r2_pooled, summary_rmse_fold_mean, ...
    summary_rmse_fold_sd, summary_mae_fold_mean, summary_mae_fold_sd, ...
    summary_successful_folds, ...
    'VariableNames', {'model', 'validation_scheme', 'pooled_RMSE', ...
    'pooled_MAE', 'pooled_R2', 'fold_RMSE_mean', 'fold_RMSE_SD', ...
    'fold_MAE_mean', 'fold_MAE_SD', 'successful_folds'});
writetable(CVSummary, [result_dir '/cv_summary.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

% Educational comparison: ordinary row-wise folds permit the model to learn
% random effects for women who also occur in the validation fold.
rng(seed);
row_order = randperm(n);
row_fold = zeros(n, 1);
for j = 1:n
    row_fold(row_order(j)) = mod(j - 1, kfold) + 1;
end

random_prediction = NaN(n, 1);
random_leaked = zeros(n, 1);
random_fold_rmse = NaN(kfold, 1);
random_fold_mae = NaN(kfold, 1);
random_fold_r2 = NaN(kfold, 1);
random_fold_leaked_records = NaN(kfold, 1);
random_fold_test_records = NaN(kfold, 1);
for fold = 1:kfold
    test_index = (row_fold == fold);
    train_index = ~test_index;
    y_train = y(train_index);
    y_test = y(test_index);
    woman_train = woman(train_index);
    woman_test = woman(test_index);
    week_mean = mean(T.week(train_index));
    bmi_mean = mean(T.bmi(train_index));
    train_week_c = T.week(train_index) - week_mean;
    test_week_c = T.week(test_index) - week_mean;
    train_bmi_c = T.bmi(train_index) - bmi_mean;
    test_bmi_c = T.bmi(test_index) - bmi_mean;
    X_train = [ones(sum(train_index), 1), train_week_c, train_bmi_c, train_week_c .^ 2];
    X_test = [ones(sum(test_index), 1), test_week_c, test_bmi_c, test_week_c .^ 2];
    Z_train = [ones(sum(train_index), 1), train_week_c];
    Z_test = [ones(sum(test_index), 1), test_week_c];

    fprintf('row_cv model=M4_RS_week2 fold=%d\n', fold);
    lme = fitlmematrix(X_train, y_train, Z_train, woman_train, ...
        'FitMethod', 'ML', ...
        'FixedEffectPredictors', {'Intercept', 'Week_c', 'BMI_c', 'Week_c2'}, ...
        'RandomEffectPredictors', {{'Intercept', 'Week_c'}}, ...
        'RandomEffectGroups', {'Woman'});
    beta = fixedEffects(lme);
    [psi, mse] = covarianceParameters(lme);
    G = psi{1};
    fold_prediction = X_test * beta;
    test_positions = find(test_index);
    test_unique_women = unique(woman_test);
    for j = 1:numel(test_unique_women)
        current_woman = test_unique_women(j);
        local_train = (woman_train == current_woman);
        local_test = (woman_test == current_woman);
        if sum(local_train) > 0
            Zi = Z_train(local_train, :);
            ri = y_train(local_train) - X_train(local_train, :) * beta;
            Vi = Zi * G * Zi' + mse * eye(sum(local_train));
            bhat = G * Zi' * (Vi \ ri);
            fold_prediction(local_test) = fold_prediction(local_test) + ...
                Z_test(local_test, :) * bhat;
            local_positions = test_positions(local_test);
            random_leaked(local_positions) = 1;
        end
    end
    random_prediction(test_index) = fold_prediction;
    residual = y_test - fold_prediction;
    random_fold_rmse(fold) = sqrt(mean(residual .^ 2));
    random_fold_mae(fold) = mean(abs(residual));
    random_fold_r2(fold) = 1 - sum(residual .^ 2) / ...
        sum((y_test - mean(y_test)) .^ 2);
    random_fold_leaked_records(fold) = sum(random_leaked(test_index));
    random_fold_test_records(fold) = sum(test_index);
end

group_final_prediction = pooled_prediction(:, 6);
group_residual = y - group_final_prediction;
random_residual = y - random_prediction;
comparison_scheme = {'group_5fold_new_women'; 'random_row_5fold_same_woman_BLUP'};
comparison_model = {'M4_RS_week2'; 'M4_RS_week2'};
comparison_rmse = [sqrt(mean(group_residual .^ 2)); sqrt(mean(random_residual .^ 2))];
comparison_mae = [mean(abs(group_residual)); mean(abs(random_residual))];
comparison_r2 = [1 - sum(group_residual .^ 2) / sum((y - mean(y)) .^ 2); ...
    1 - sum(random_residual .^ 2) / sum((y - mean(y)) .^ 2)];
comparison_leaked_records = [0; sum(random_leaked)];
comparison_total_records = [n; n];
comparison_leaked_fraction = comparison_leaked_records ./ comparison_total_records;
comparison_interpretation = {
    'Primary estimate for entirely unseen women; validation uses fixed effects only';
    'Educational leakage comparison; same-woman training records inform validation BLUPs'
    };
RandomVsGroup = table(comparison_scheme, comparison_model, comparison_rmse, ...
    comparison_mae, comparison_r2, comparison_leaked_records, ...
    comparison_total_records, comparison_leaked_fraction, comparison_interpretation, ...
    'VariableNames', {'validation_scheme', 'model', 'pooled_RMSE', ...
    'pooled_MAE', 'pooled_R2', 'test_records_with_same_woman_in_training', ...
    'total_test_records', 'leakage_fraction', 'interpretation'});
writetable(RandomVsGroup, [result_dir '/random_vs_group_cv.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

RandomFold = table((1:kfold)', random_fold_test_records, ...
    random_fold_leaked_records, random_fold_rmse, random_fold_mae, random_fold_r2, ...
    'VariableNames', {'fold', 'test_records', ...
    'test_records_with_same_woman_in_training', 'RMSE', 'MAE', 'R2'});
writetable(RandomFold, [result_dir '/random_row_cv_fold_metrics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('group_cv_final_RMSE=%.8f random_row_cv_final_RMSE=%.8f\n', ...
    comparison_rmse(1), comparison_rmse(2));
fprintf('random_row_leakage_fraction=%.8f\n', comparison_leaked_fraction(2));
fprintf('CROSS_VALIDATION_PASS\n');
