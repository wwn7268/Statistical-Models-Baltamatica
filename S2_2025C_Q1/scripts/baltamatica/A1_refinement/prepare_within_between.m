clear;
clc;

input_file = '../../../02_clean_data/q1_main_draw_level.csv';
data_dir = '../../data';
result_dir = '../../results';

T = readtable(input_file);
patient_id = T.woman_id;
patient_ids = unique(patient_id);
n = height(T);
n_patients = numel(patient_ids);

mean_week_patient = NaN(n_patients, 1);
mean_bmi_patient = NaN(n_patients, 1);
mean_y_patient = NaN(n_patients, 1);
bmi_within_sd = NaN(n_patients, 1);
bmi_range = NaN(n_patients, 1);
week_within_sd = NaN(n_patients, 1);
week_range = NaN(n_patients, 1);
records_patient = NaN(n_patients, 1);

for j = 1:n_patients
    idx = (patient_id == patient_ids(j));
    patient_week = T.week(idx);
    patient_bmi = T.bmi(idx);
    patient_y = T.y_pct(idx);
    records_patient(j) = sum(idx);
    mean_week_patient(j) = mean(patient_week);
    mean_bmi_patient(j) = mean(patient_bmi);
    mean_y_patient(j) = mean(patient_y);
    if sum(idx) > 1
        bmi_within_sd(j) = std(patient_bmi);
        week_within_sd(j) = std(patient_week);
    else
        bmi_within_sd(j) = 0;
        week_within_sd(j) = 0;
    end
    bmi_range(j) = max(patient_bmi) - min(patient_bmi);
    week_range(j) = max(patient_week) - min(patient_week);
end

% Equal-patient grand means are used as between-person reference values.
grand_week_equal_patient = mean(mean_week_patient);
grand_bmi_equal_patient = mean(mean_bmi_patient);
record_mean_week = mean(T.week);
record_mean_bmi = mean(T.bmi);

mean_Week_patient = NaN(n, 1);
Week_within = NaN(n, 1);
Week_between = NaN(n, 1);
mean_BMI_patient = NaN(n, 1);
BMI_within = NaN(n, 1);
BMI_between = NaN(n, 1);
mean_Y_patient = NaN(n, 1);
Y_within = NaN(n, 1);

for j = 1:n_patients
    idx = (patient_id == patient_ids(j));
    mean_Week_patient(idx) = mean_week_patient(j);
    Week_within(idx) = T.week(idx) - mean_week_patient(j);
    Week_between(idx) = mean_week_patient(j) - grand_week_equal_patient;
    mean_BMI_patient(idx) = mean_bmi_patient(j);
    BMI_within(idx) = T.bmi(idx) - mean_bmi_patient(j);
    BMI_between(idx) = mean_bmi_patient(j) - grand_bmi_equal_patient;
    mean_Y_patient(idx) = mean_y_patient(j);
    Y_within(idx) = T.y_pct(idx) - mean_y_patient(j);
end

BMI_c_record_mean = T.bmi - record_mean_bmi;

WithinBetween = table(patient_id, T.draw_id, T.woman_code, T.week, ...
    mean_Week_patient, Week_within, Week_between, T.bmi, ...
    BMI_c_record_mean, mean_BMI_patient, BMI_within, BMI_between, ...
    T.y_pct, T.y_prop, mean_Y_patient, Y_within, ...
    'VariableNames', {'patient_id', 'draw_id', 'patient_code', 'Week', ...
    'mean_Week_patient', 'Week_within', 'Week_between', 'BMI', ...
    'BMI_c', 'mean_BMI_patient', 'BMI_within', 'BMI_between', ...
    'Y', 'Y_proportion', 'mean_Y_patient', 'Y_within'});
writetable(WithinBetween, [data_dir '/within_between_variables.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');
writetable(WithinBetween, [data_dir '/within_between_variables.csv']);

BMIWithin = table(patient_ids, records_patient, mean_bmi_patient, ...
    bmi_within_sd, bmi_range, mean_week_patient, week_within_sd, week_range, ...
    'VariableNames', {'patient_id', 'n_records', 'mean_BMI_patient', ...
    'BMI_within_SD', 'BMI_range', 'mean_Week_patient', ...
    'Week_within_SD', 'Week_range'});
writetable(BMIWithin, [result_dir '/bmi_level_structure.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

max_abs_patient_mean_week_within = 0;
max_abs_patient_mean_bmi_within = 0;
for j = 1:n_patients
    idx = (patient_id == patient_ids(j));
    max_abs_patient_mean_week_within = max(max_abs_patient_mean_week_within, ...
        abs(mean(Week_within(idx))));
    max_abs_patient_mean_bmi_within = max(max_abs_patient_mean_bmi_within, ...
        abs(mean(BMI_within(idx))));
end

audit_metric = {'n_records'; 'n_patients'; 'grand_week_equal_patient'; ...
    'record_mean_week'; 'grand_bmi_equal_patient'; 'record_mean_bmi'; ...
    'max_abs_patient_mean_Week_within'; ...
    'max_abs_patient_mean_BMI_within'; 'median_BMI_within_SD'; ...
    'mean_BMI_within_SD'; 'median_BMI_range'; 'mean_BMI_range'; ...
    'patients_zero_BMI_range'; 'patients_BMI_range_gt_1'; ...
    'correlation_BMI_within_Week_within'};
audit_value = [n; n_patients; grand_week_equal_patient; record_mean_week; ...
    grand_bmi_equal_patient; record_mean_bmi; ...
    max_abs_patient_mean_week_within; max_abs_patient_mean_bmi_within; ...
    median(bmi_within_sd); mean(bmi_within_sd); median(bmi_range); ...
    mean(bmi_range); sum(bmi_range < 1e-12); sum(bmi_range > 1); ...
    corr(BMI_within, Week_within)];
audit_definition = {
    'main draw-level observations';
    'unique women';
    'unweighted mean of 267 patient-specific mean weeks; between reference';
    'record-weighted mean week; reported for comparison only';
    'unweighted mean of 267 patient-specific mean BMI values; between reference';
    'record-weighted mean BMI; used for legacy single BMI_c model';
    'numerical centering verification';
    'numerical centering verification';
    'patient-level distribution summary';
    'patient-level distribution summary';
    'patient-level distribution summary';
    'patient-level distribution summary';
    'patient-level count';
    'patient-level count';
    'record-level within-person association of covariate changes'
    };
Audit = table(audit_metric, audit_value, audit_definition, ...
    'VariableNames', {'metric', 'value', 'definition'});
writetable(Audit, [result_dir '/within_between_decomposition_audit.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

between_lm = fitlm(mean_week_patient, mean_y_patient);
within_lm = fitlm(Week_within, Y_within);
between_ci = coefCI(between_lm);
within_ci = coefCI(within_lm);
relation = {'between_patient_means'; 'within_patient_centered'};
slope = [between_lm.Coefficients.Estimate(2); within_lm.Coefficients.Estimate(2)];
se = [between_lm.Coefficients.SE(2); within_lm.Coefficients.SE(2)];
p_value = [between_lm.Coefficients.pValue(2); within_lm.Coefficients.pValue(2)];
ci_lower = [between_ci(2, 1); within_ci(2, 1)];
ci_upper = [between_ci(2, 2); within_ci(2, 2)];
r = [corr(mean_week_patient, mean_y_patient); corr(Week_within, Y_within)];
n_units = [n_patients; n];
DescriptiveSlopes = table(relation, n_units, r, slope, se, p_value, ...
    ci_lower, ci_upper, ...
    'VariableNames', {'relation', 'n_units', 'correlation', 'OLS_slope', ...
    'SE', 'p_value', 'CI95_lower', 'CI95_upper'});
writetable(DescriptiveSlopes, [result_dir '/within_between_descriptive_slopes.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

PatientMeans = table(patient_ids, records_patient, mean_week_patient, ...
    mean_y_patient, mean_bmi_patient, ...
    'VariableNames', {'patient_id', 'n_records', 'mean_Week_patient', ...
    'mean_Y_patient', 'mean_BMI_patient'});
writetable(PatientMeans, [data_dir '/patient_level_means.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('grand_week_equal_patient=%.12f record_mean_week=%.12f\n', ...
    grand_week_equal_patient, record_mean_week);
fprintf('max_abs_patient_mean_Week_within=%.3e\n', ...
    max_abs_patient_mean_week_within);
fprintf('PREPARE_WITHIN_BETWEEN_PASS\n');
