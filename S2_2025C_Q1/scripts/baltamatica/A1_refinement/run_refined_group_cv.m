clear;
clc;

data_file = '../../data/within_between_variables.csv';
fold_file = '../../data/group_cv_folds.csv';
result_dir = '../../results';
T = readtable(data_file);
F = readtable(fold_file);

y = T.Y;
week = T.Week;
bmi = T.BMI;
patient = T.patient_id;
n = numel(y);
patient_ids = unique(patient);
n_patients = numel(patient_ids);
kfold = 5;
seed = 20250904;

% Reuse the frozen Stage A patient-level folds exactly.
patient_fold = zeros(n_patients, 1);
for j = 1:n_patients
    row = find(F.woman_id == patient_ids(j), 1);
    patient_fold(j) = F.group_cv_fold(row);
end
record_group_fold = zeros(n, 1);
for j = 1:n_patients
    record_group_fold(patient == patient_ids(j)) = patient_fold(j);
end

model_names = {'M1_OLS_linear'; 'M2_OLS_interaction'; ...
    'WB_M3_RI_WB2'; 'WB_M4_RS_WB2'};
n_models = numel(model_names);

metric_model = cell(n_models * kfold, 1);
metric_scheme = repmat({'group_5fold'}, n_models * kfold, 1);
metric_fold = NaN(n_models * kfold, 1);
metric_train_patients = NaN(n_models * kfold, 1);
metric_test_patients = NaN(n_models * kfold, 1);
metric_train_records = NaN(n_models * kfold, 1);
metric_test_records = NaN(n_models * kfold, 1);
metric_rmse = NaN(n_models * kfold, 1);
metric_mae = NaN(n_models * kfold, 1);
metric_r2 = NaN(n_models * kfold, 1);
metric_status = repmat({'not_run'}, n_models * kfold, 1);
pooled_prediction = NaN(n, n_models);

for fold = 1:kfold
    test_index = (record_group_fold == fold);
    train_index = ~test_index;
    y_train = y(train_index);
    y_test = y(test_index);
    patient_train = patient(train_index);
    patient_test = patient(test_index);
    week_train = week(train_index);
    week_test = week(test_index);
    bmi_train = bmi(train_index);
    bmi_test = bmi(test_index);

    train_ids = unique(patient_train);
    test_ids = unique(patient_test);
    train_patient_mean_week = NaN(numel(train_ids), 1);
    train_mean_for_record = NaN(sum(train_index), 1);
    for j = 1:numel(train_ids)
        current = (patient_train == train_ids(j));
        train_patient_mean_week(j) = mean(week_train(current));
        train_mean_for_record(current) = train_patient_mean_week(j);
    end
    test_patient_mean_week = NaN(numel(test_ids), 1);
    test_mean_for_record = NaN(sum(test_index), 1);
    for j = 1:numel(test_ids)
        current = (patient_test == test_ids(j));
        test_patient_mean_week(j) = mean(week_test(current));
        test_mean_for_record(current) = test_patient_mean_week(j);
    end

    grand_week_equal_patient = mean(train_patient_mean_week);
    train_week_within = week_train - train_mean_for_record;
    test_week_within = week_test - test_mean_for_record;
    train_week_between = train_mean_for_record - grand_week_equal_patient;
    test_week_between = test_mean_for_record - grand_week_equal_patient;
    train_bmi_c = bmi_train - mean(bmi_train);
    test_bmi_c = bmi_test - mean(bmi_train);

    train_week_c = week_train - mean(week_train);
    test_week_c = week_test - mean(week_train);
    X_train_m1 = [ones(sum(train_index), 1), train_week_c, train_bmi_c];
    X_test_m1 = [ones(sum(test_index), 1), test_week_c, test_bmi_c];
    X_train_m2 = [X_train_m1, train_week_c .* train_bmi_c];
    X_test_m2 = [X_test_m1, test_week_c .* test_bmi_c];
    X_train_wb = [ones(sum(train_index), 1), train_week_within, ...
        train_week_within .^ 2, train_week_between, train_bmi_c];
    X_test_wb = [ones(sum(test_index), 1), test_week_within, ...
        test_week_within .^ 2, test_week_between, test_bmi_c];

    for model_index = 1:n_models
        metric_row = (model_index - 1) * kfold + fold;
        metric_model{metric_row} = model_names{model_index};
        metric_fold(metric_row) = fold;
        metric_train_patients(metric_row) = numel(train_ids);
        metric_test_patients(metric_row) = numel(test_ids);
        metric_train_records(metric_row) = sum(train_index);
        metric_test_records(metric_row) = sum(test_index);
        fprintf('refined_group_cv model=%s fold=%d\n', ...
            model_names{model_index}, fold);

        try
            if model_index == 1
                beta = X_train_m1 \ y_train;
                test_prediction = X_test_m1 * beta;
            elseif model_index == 2
                beta = X_train_m2 \ y_train;
                test_prediction = X_test_m2 * beta;
            elseif model_index == 3
                Z_train = ones(sum(train_index), 1);
                lme = fitlmematrix(X_train_wb, y_train, Z_train, ...
                    patient_train, 'FitMethod', 'ML', ...
                    'FixedEffectPredictors', {'Intercept', 'Week_within', ...
                    'Week_within2', 'Week_between', 'BMI_c'}, ...
                    'RandomEffectPredictors', {{'Intercept'}}, ...
                    'RandomEffectGroups', {'Patient'});
                beta = fixedEffects(lme);
                test_prediction = X_test_wb * beta;
            else
                Z_train = [ones(sum(train_index), 1), train_week_within];
                lme = fitlmematrix(X_train_wb, y_train, Z_train, ...
                    patient_train, 'FitMethod', 'ML', ...
                    'FixedEffectPredictors', {'Intercept', 'Week_within', ...
                    'Week_within2', 'Week_between', 'BMI_c'}, ...
                    'RandomEffectPredictors', {{'Intercept', 'Week_within'}}, ...
                    'RandomEffectGroups', {'Patient'});
                beta = fixedEffects(lme);
                test_prediction = X_test_wb * beta;
            end

            residual = y_test - test_prediction;
            metric_rmse(metric_row) = sqrt(mean(residual .^ 2));
            metric_mae(metric_row) = mean(abs(residual));
            metric_r2(metric_row) = 1 - sum(residual .^ 2) / ...
                sum((y_test - mean(y_test)) .^ 2);
            metric_status{metric_row} = 'fit_completed';
            pooled_prediction(test_index, model_index) = test_prediction;
        catch ME
            metric_status{metric_row} = 'failed';
            fprintf('refined_group_cv_failed model=%s fold=%d\n', ...
                model_names{model_index}, fold);
        end
    end
end

FoldMetrics = table(metric_model, metric_scheme, metric_fold, ...
    metric_train_patients, metric_test_patients, metric_train_records, ...
    metric_test_records, metric_rmse, metric_mae, metric_r2, metric_status, ...
    'VariableNames', {'model', 'validation_scheme', 'fold', ...
    'train_patients', 'test_patients', 'train_records', 'test_records', ...
    'RMSE', 'MAE', 'R2', 'status'});
writetable(FoldMetrics, [result_dir '/group_cv_refined_fold_metrics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

prediction_model = cell(n * n_models, 1);
prediction_scheme = repmat({'group_5fold'}, n * n_models, 1);
prediction_row = NaN(n * n_models, 1);
prediction_patient = NaN(n * n_models, 1);
prediction_fold = NaN(n * n_models, 1);
prediction_observed = NaN(n * n_models, 1);
prediction_value = NaN(n * n_models, 1);
counter = 0;
for model_index = 1:n_models
    for row_index = 1:n
        counter = counter + 1;
        prediction_model{counter} = model_names{model_index};
        prediction_row(counter) = row_index;
        prediction_patient(counter) = patient(row_index);
        prediction_fold(counter) = record_group_fold(row_index);
        prediction_observed(counter) = y(row_index);
        prediction_value(counter) = pooled_prediction(row_index, model_index);
    end
end
PredictionTable = table(prediction_model, prediction_scheme, prediction_row, ...
    prediction_patient, prediction_fold, prediction_observed, prediction_value, ...
    'VariableNames', {'model', 'validation_scheme', 'row_id', 'patient_id', ...
    'fold', 'observed_Y_pct', 'predicted_Y_pct'});
writetable(PredictionTable, [result_dir '/group_cv_refined_predictions.csv']);

summary_model = model_names;
summary_scheme = repmat({'group_5fold_new_patients_fixed_effects'}, n_models, 1);
summary_scope = repmat({'entirely_unseen_patients'}, n_models, 1);
summary_rmse_pooled = NaN(n_models, 1);
summary_mae_pooled = NaN(n_models, 1);
summary_r2_pooled = NaN(n_models, 1);
summary_rmse_fold_mean = NaN(n_models, 1);
summary_rmse_fold_sd = NaN(n_models, 1);
summary_successful_folds = NaN(n_models, 1);
for model_index = 1:n_models
    residual = y - pooled_prediction(:, model_index);
    complete = isfinite(residual);
    summary_rmse_pooled(model_index) = sqrt(mean(residual(complete) .^ 2));
    summary_mae_pooled(model_index) = mean(abs(residual(complete)));
    summary_r2_pooled(model_index) = 1 - sum(residual(complete) .^ 2) / ...
        sum((y(complete) - mean(y(complete))) .^ 2);
    rows = ((model_index - 1) * kfold + 1):(model_index * kfold);
    fold_rmse = metric_rmse(rows);
    valid = isfinite(fold_rmse);
    summary_rmse_fold_mean(model_index) = mean(fold_rmse(valid));
    summary_rmse_fold_sd(model_index) = std(fold_rmse(valid));
    summary_successful_folds(model_index) = sum(valid);
end

% Educational row-wise CV: same-patient outcomes in training inform BLUPs.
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
    patient_train = patient(train_index);
    patient_test = patient(test_index);
    week_train = week(train_index);
    week_test = week(test_index);
    bmi_train = bmi(train_index);
    bmi_test = bmi(test_index);
    train_ids = unique(patient_train);
    test_ids = unique(patient_test);

    train_patient_mean_week = NaN(numel(train_ids), 1);
    train_mean_for_record = NaN(sum(train_index), 1);
    for j = 1:numel(train_ids)
        current = (patient_train == train_ids(j));
        train_patient_mean_week(j) = mean(week_train(current));
        train_mean_for_record(current) = train_patient_mean_week(j);
    end
    train_grand = mean(train_patient_mean_week);
    test_mean_for_record = NaN(sum(test_index), 1);
    test_leaked_local = zeros(sum(test_index), 1);
    for j = 1:numel(test_ids)
        current_test = (patient_test == test_ids(j));
        train_position = find(train_ids == test_ids(j), 1);
        if isempty(train_position)
            test_mean_for_record(current_test) = mean(week_test(current_test));
        else
            test_mean_for_record(current_test) = ...
                train_patient_mean_week(train_position);
            test_leaked_local(current_test) = 1;
        end
    end

    train_week_within = week_train - train_mean_for_record;
    test_week_within = week_test - test_mean_for_record;
    train_week_between = train_mean_for_record - train_grand;
    test_week_between = test_mean_for_record - train_grand;
    train_bmi_c = bmi_train - mean(bmi_train);
    test_bmi_c = bmi_test - mean(bmi_train);
    X_train = [ones(sum(train_index), 1), train_week_within, ...
        train_week_within .^ 2, train_week_between, train_bmi_c];
    X_test = [ones(sum(test_index), 1), test_week_within, ...
        test_week_within .^ 2, test_week_between, test_bmi_c];
    Z_train = [ones(sum(train_index), 1), train_week_within];
    Z_test = [ones(sum(test_index), 1), test_week_within];

    fprintf('refined_row_cv model=WB_M4_RS_WB2 fold=%d\n', fold);
    lme = fitlmematrix(X_train, y_train, Z_train, patient_train, ...
        'FitMethod', 'ML', ...
        'FixedEffectPredictors', {'Intercept', 'Week_within', ...
        'Week_within2', 'Week_between', 'BMI_c'}, ...
        'RandomEffectPredictors', {{'Intercept', 'Week_within'}}, ...
        'RandomEffectGroups', {'Patient'});
    beta = fixedEffects(lme);
    [psi, mse] = covarianceParameters(lme);
    G = psi{1};
    fold_prediction = X_test * beta;
    test_positions = find(test_index);
    for j = 1:numel(test_ids)
        current_patient = test_ids(j);
        local_train = (patient_train == current_patient);
        local_test = (patient_test == current_patient);
        if sum(local_train) > 0
            Zi = Z_train(local_train, :);
            ri = y_train(local_train) - X_train(local_train, :) * beta;
            Vi = Zi * G * Zi' + mse * eye(sum(local_train));
            bhat = G * Zi' * (Vi \ ri);
            fold_prediction(local_test) = fold_prediction(local_test) + ...
                Z_test(local_test, :) * bhat;
        end
    end
    random_prediction(test_index) = fold_prediction;
    local_positions = test_positions(test_leaked_local == 1);
    random_leaked(local_positions) = 1;
    residual = y_test - fold_prediction;
    random_fold_rmse(fold) = sqrt(mean(residual .^ 2));
    random_fold_mae(fold) = mean(abs(residual));
    random_fold_r2(fold) = 1 - sum(residual .^ 2) / ...
        sum((y_test - mean(y_test)) .^ 2);
    random_fold_leaked_records(fold) = sum(test_leaked_local);
    random_fold_test_records(fold) = sum(test_index);
end

RandomFold = table((1:kfold)', random_fold_test_records, ...
    random_fold_leaked_records, random_fold_rmse, random_fold_mae, ...
    random_fold_r2, ...
    'VariableNames', {'fold', 'test_records', ...
    'test_records_with_same_patient_in_training', 'RMSE', 'MAE', 'R2'});
writetable(RandomFold, [result_dir '/record_random_cv_refined_fold_metrics.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

random_residual = y - random_prediction;
all_model = [summary_model; {'WB_M4_RS_WB2'}];
all_scheme = [summary_scheme; {'record_5fold_same_patient_BLUP'}];
all_scope = [summary_scope; {'partly_observed_patients_information_leakage_demo'}];
all_rmse = [summary_rmse_pooled; sqrt(mean(random_residual .^ 2))];
all_mae = [summary_mae_pooled; mean(abs(random_residual))];
all_r2 = [summary_r2_pooled; 1 - sum(random_residual .^ 2) / ...
    sum((y - mean(y)) .^ 2)];
all_fold_rmse_mean = [summary_rmse_fold_mean; mean(random_fold_rmse)];
all_fold_rmse_sd = [summary_rmse_fold_sd; std(random_fold_rmse)];
all_successful_folds = [summary_successful_folds; kfold];
all_same_patient_information = [zeros(n_models, 1); 1];
all_leakage_fraction = [zeros(n_models, 1); sum(random_leaked) / n];
all_interpretation = {
    'Primary new-patient prediction; fixed effects only';
    'Primary new-patient prediction; fixed effects only';
    'Primary new-patient prediction; random effects set to zero';
    'Primary new-patient prediction; random effects set to zero';
    'Educational comparison only; same-patient training outcomes inform BLUPs'
    };

CVSummary = table(all_model, all_scheme, all_scope, all_rmse, all_mae, ...
    all_r2, all_fold_rmse_mean, all_fold_rmse_sd, all_successful_folds, ...
    all_same_patient_information, all_leakage_fraction, all_interpretation, ...
    'VariableNames', {'model', 'validation_scheme', 'prediction_scope', ...
    'pooled_RMSE', 'pooled_MAE', 'pooled_R2', 'fold_RMSE_mean', ...
    'fold_RMSE_SD', 'successful_folds', 'same_patient_information_used', ...
    'leakage_fraction', 'interpretation'});
writetable(CVSummary, [result_dir '/group_cv_refined.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('best_new_patient_RMSE=%.8f\n', min(summary_rmse_pooled));
fprintf('row_cv_leakage_fraction=%.8f\n', sum(random_leaked) / n);
fprintf('REFINED_GROUP_CV_PASS\n');
