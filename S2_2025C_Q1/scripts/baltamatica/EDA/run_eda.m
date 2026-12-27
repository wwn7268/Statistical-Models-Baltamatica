clear;
clc;

data_file = '../../02_clean_data/q1_main_draw_level.csv';
result_dir = '../../05_results';

T = readtable(data_file);
week = T.week;
bmi = T.bmi;
y = T.y_pct;
woman_id = T.woman_id;
n = numel(y);
woman_levels = unique(woman_id);
n_women = numel(woman_levels);

fprintf('EDA records=%d women=%d\n', n, n_women);

[r_week, p_week] = corr(y, week, 'Type', 'Pearson');
[rho_week, ps_week] = corr(y, week, 'Type', 'Spearman');
[r_bmi, p_bmi] = corr(y, bmi, 'Type', 'Pearson');
[rho_bmi, ps_bmi] = corr(y, bmi, 'Type', 'Spearman');
[pr_week, pp_week] = partialcorr(y, week, bmi, 'Type', 'pearson');
[pr_bmi, pp_bmi] = partialcorr(y, bmi, week, 'Type', 'pearson');

woman_mean_y = NaN(n_women, 1);
woman_mean_week = NaN(n_women, 1);
woman_mean_bmi = NaN(n_women, 1);
woman_n = zeros(n_women, 1);
woman_week_span = NaN(n_women, 1);
within_y = NaN(n, 1);
within_week = NaN(n, 1);
within_bmi = NaN(n, 1);

for j = 1:n_women
    id = woman_levels(j);
    idx = find(woman_id == id);
    woman_n(j) = numel(idx);
    woman_mean_y(j) = mean(y(idx));
    woman_mean_week(j) = mean(week(idx));
    woman_mean_bmi(j) = mean(bmi(idx));
    woman_week_span(j) = max(week(idx)) - min(week(idx));
    within_y(idx) = y(idx) - woman_mean_y(j);
    within_week(idx) = week(idx) - woman_mean_week(j);
    within_bmi(idx) = bmi(idx) - woman_mean_bmi(j);
end

[r_between_week, p_between_week] = corr(woman_mean_y, woman_mean_week, 'Type', 'Pearson');
[r_between_bmi, p_between_bmi] = corr(woman_mean_y, woman_mean_bmi, 'Type', 'Pearson');
[r_within_week, p_within_week] = corr(within_y, within_week, 'Type', 'Pearson');
[r_within_bmi, p_within_bmi] = corr(within_y, within_bmi, 'Type', 'Pearson');

analysis = {
    'draw_level'; 'draw_level'; 'draw_level'; 'draw_level';
    'draw_level_partial'; 'draw_level_partial';
    'between_woman'; 'between_woman'; 'within_woman_centered'; 'within_woman_centered'
    };
method = {
    'Pearson'; 'Spearman'; 'Pearson'; 'Spearman';
    'Pearson_partial'; 'Pearson_partial';
    'Pearson'; 'Pearson'; 'Pearson'; 'Pearson'
    };
outcome = repmat({'Y_concentration_percentage_points'}, 10, 1);
predictor = {
    'gestational_week'; 'gestational_week'; 'BMI'; 'BMI';
    'gestational_week_adjusted_for_BMI'; 'BMI_adjusted_for_gestational_week';
    'mean_gestational_week'; 'mean_BMI';
    'gestational_week_deviation'; 'BMI_deviation'
    };
estimate = [r_week; rho_week; r_bmi; rho_bmi; pr_week; pr_bmi; ...
    r_between_week; r_between_bmi; r_within_week; r_within_bmi];
p_value = [p_week; ps_week; p_bmi; ps_bmi; pp_week; pp_bmi; ...
    p_between_week; p_between_bmi; p_within_week; p_within_bmi];
interpretation = repmat({'descriptive_only_repeated_observations_not_independent'}, 10, 1);
CorrelationTable = table(analysis, method, outcome, predictor, estimate, p_value, interpretation, ...
    'VariableNames', {'analysis_level', 'method', 'outcome', 'predictor', ...
    'estimate', 'p_value', 'interpretation'});
writetable(CorrelationTable, [result_dir '/m0_correlations.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

variable = {'gestational_week'; 'BMI'; 'Y_concentration_percentage_points'; ...
    'GC_content'; 'technical_replicates_per_draw'; 'observations_per_woman'; ...
    'gestational_week_span_per_woman'};
S = [summary_vector(week); summary_vector(bmi); summary_vector(y); ...
    summary_vector(T.gc_content); summary_vector(T.technical_replicates); ...
    summary_vector(woman_n); summary_vector(woman_week_span)];
DescriptiveTable = table(variable, S(:, 1), S(:, 2), S(:, 3), S(:, 4), ...
    S(:, 5), S(:, 6), S(:, 7), S(:, 8), ...
    'VariableNames', {'variable', 'n', 'mean', 'sd', 'min', 'p25', 'median', 'p75', 'max'});
writetable(DescriptiveTable, [result_dir '/eda_descriptive.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

stratum_name = {'[20,28)'; '[28,32)'; '[32,36)'; '[36,40)'; '[40,+inf)'};
lower_bound = [20; 28; 32; 36; 40];
upper_bound = [28; 32; 36; 40; Inf];
stratum_n = zeros(5, 1);
stratum_women = zeros(5, 1);
week_slope = NaN(5, 1);
week_slope_se = NaN(5, 1);
week_slope_p = NaN(5, 1);
pearson_r = NaN(5, 1);
spearman_rho = NaN(5, 1);
for j = 1:5
    idx = bmi >= lower_bound(j) & bmi < upper_bound(j);
    stratum_n(j) = sum(idx);
    stratum_women(j) = numel(unique(woman_id(idx)));
    if stratum_n(j) >= 4
        mdl = fitlm(week(idx), y(idx));
        week_slope(j) = mdl.Coefficients.Estimate(2);
        week_slope_se(j) = mdl.Coefficients.SE(2);
        week_slope_p(j) = mdl.Coefficients.pValue(2);
        pearson_r(j) = corr(y(idx), week(idx), 'Type', 'Pearson');
        spearman_rho(j) = corr(y(idx), week(idx), 'Type', 'Spearman');
    end
end
StrataTable = table(stratum_name, lower_bound, upper_bound, stratum_n, ...
    stratum_women, week_slope, week_slope_se, week_slope_p, pearson_r, ...
    spearman_rho, ...
    'VariableNames', {'BMI_stratum', 'lower_bound', 'upper_bound', 'n_draws', ...
    'n_women', 'OLS_week_slope', 'slope_SE', 'slope_p_value', ...
    'Pearson_r', 'Spearman_rho'});
writetable(StrataTable, [result_dir '/bmi_stratified_trends.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

within_ss = sum(within_y .^ 2);
within_df = n - n_women;
within_variance = within_ss / within_df;
between_variance_unweighted = var(woman_mean_y);
total_variance = var(y);
empirical_variance_ratio = between_variance_unweighted / ...
    (between_variance_unweighted + within_variance);
variation_component = {'total_draw_level'; 'within_woman'; 'between_woman_unweighted'; ...
    'empirical_between_share'};
variation_value = [total_variance; within_variance; between_variance_unweighted; ...
    empirical_variance_ratio];
variation_unit = {'percentage_points_squared'; 'percentage_points_squared'; ...
    'percentage_points_squared'; 'proportion'};
VariationTable = table(variation_component, variation_value, variation_unit, ...
    'VariableNames', {'component', 'value', 'unit'});
writetable(VariationTable, [result_dir '/within_between_variation.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

candidate = woman_n >= 4 & woman_week_span >= 8;
candidate_levels = woman_levels(candidate);
candidate_bmi = woman_mean_bmi(candidate);
[~, order] = sort(candidate_bmi);
candidate_levels = candidate_levels(order);
n_candidate = numel(candidate_levels);
n_select = min(12, n_candidate);
positions = unique(round(linspace(1, n_candidate, n_select)));
selected_ids = candidate_levels(positions);
selected = ismember(woman_id, selected_ids);
TrajectoryTable = T(selected, {'draw_id', 'woman_id', 'woman_code', ...
    'draw_count', 'week', 'bmi', 'y_pct'});
writetable(TrajectoryTable, [result_dir '/representative_trajectories.csv']);

fprintf('pearson_y_week=%.8f p=%.8g\n', r_week, p_week);
fprintf('pearson_y_bmi=%.8f p=%.8g\n', r_bmi, p_bmi);
fprintf('within_y_week=%.8f p=%.8g\n', r_within_week, p_within_week);
fprintf('between_y_bmi=%.8f p=%.8g\n', r_between_bmi, p_between_bmi);
fprintf('representative_women=%d\n', numel(selected_ids));
fprintf('EDA_PASS\n');
