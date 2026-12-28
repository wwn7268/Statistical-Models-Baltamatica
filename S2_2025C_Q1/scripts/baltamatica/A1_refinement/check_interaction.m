clear;
T = readtable('../../data/within_between_variables.csv');
w = T.Week - mean(T.Week);
b = T.BMI - mean(T.BMI);
one = ones(numel(w), 1);
labels = {'M2_plus_random_intercept'; 'historical_M3_plus_interaction'};
estimate = NaN(2, 1);
se = NaN(2, 1);
df = NaN(2, 1);
p = NaN(2, 1);
for i = 1:2
    X = [one, w, b, w .* b];
    names = {'Intercept', 'Week_c', 'BMI_c', 'Interaction'};
    if i == 2
        X = [one, w, b, w .^ 2, w .* b];
        names = {'Intercept', 'Week_c', 'BMI_c', 'Week_c2', 'Interaction'};
    end
    m = fitlmematrix(X, T.Y, one, T.patient_id, 'FitMethod', 'ML', ...
        'FixedEffectPredictors', names, 'RandomEffectPredictors', {{'Intercept'}}, ...
        'RandomEffectGroups', {'Patient'});
    [beta, ~, stats] = fixedEffects(m);
    j = size(X, 2);
    estimate(i) = beta(j);
    se(i) = stats.SE(j);
    df(i) = stats.DF(j);
    p(i) = stats.pValue(j);
end
if any(~isfinite(p)) || any(~isfinite(estimate))
    error('Non-finite interaction test.');
end
result = table(labels, estimate, se, df, p, ...
    'VariableNames', {'model', 'estimate', 'SE', 'DF', 'p_value'});
writetable(result, '../../results/interaction_sensitivity.tsv', ...
    'FileType', 'text', 'Delimiter', 'tab');
fprintf('INTERACTION_TEST_PASS\n');
