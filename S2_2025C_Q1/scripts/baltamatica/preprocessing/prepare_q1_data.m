clear;
clc;

input_file = '../../01_raw_data/附件.xlsx';
clean_dir = '../../02_clean_data';
result_dir = '../../05_results';

fprintf('Q1 preprocessing started\n');
[~, ~, raw] = xlsread(input_file, 1);
n = size(raw, 1) - 1;
fprintf('raw_records=%d raw_columns=%d\n', n, size(raw, 2));

original_excel_row = (2:(n + 1))';
sample_no = NaN(n, 1);
woman_code = cell(n, 1);
age = NaN(n, 1);
height_cm = NaN(n, 1);
weight_kg = NaN(n, 1);
lmp_text = cell(n, 1);
ivf_text = cell(n, 1);
detection_date = NaN(n, 1);
draw_count = NaN(n, 1);
week_raw = cell(n, 1);
week = NaN(n, 1);
week_integer = NaN(n, 1);
week_day = NaN(n, 1);
week_parse_ok = false(n, 1);
bmi = NaN(n, 1);
raw_reads = NaN(n, 1);
mapping_ratio = NaN(n, 1);
duplicate_ratio = NaN(n, 1);
unique_reads = NaN(n, 1);
gc_content = NaN(n, 1);
y_z = NaN(n, 1);
y_prop = NaN(n, 1);
filtered_ratio = NaN(n, 1);

for i = 1:n
    r = i + 1;
    sample_no(i) = cellnum(raw{r, 1});
    woman_code{i} = celltext(raw{r, 2});
    age(i) = cellnum(raw{r, 3});
    height_cm(i) = cellnum(raw{r, 4});
    weight_kg(i) = cellnum(raw{r, 5});
    lmp_text{i} = celltext(raw{r, 6});
    ivf_text{i} = celltext(raw{r, 7});
    detection_date(i) = date_key_from_cell(raw{r, 8});
    draw_count(i) = cellnum(raw{r, 9});
    week_raw{i} = celltext(raw{r, 10});
    [week(i), week_integer(i), week_day(i), week_parse_ok(i)] = ...
        parse_gestational_age(raw{r, 10});
    bmi(i) = cellnum(raw{r, 11});
    raw_reads(i) = cellnum(raw{r, 12});
    mapping_ratio(i) = cellnum(raw{r, 13});
    duplicate_ratio(i) = cellnum(raw{r, 14});
    unique_reads(i) = cellnum(raw{r, 15});
    gc_content(i) = cellnum(raw{r, 16});
    y_z(i) = cellnum(raw{r, 21});
    y_prop(i) = cellnum(raw{r, 22});
    filtered_ratio(i) = cellnum(raw{r, 27});
end

[woman_codes, ~, woman_id] = unique(woman_code);
n_women = numel(woman_codes);
records_per_woman = accumarray(woman_id, 1, [n_women, 1]);

bmi_recomputed = weight_kg ./ ((height_cm ./ 100) .^ 2);
bmi_abs_diff = abs(bmi - bmi_recomputed);
y_pct = 100 .* y_prop;
week_days = round(7 .* week);

valid_id = ~cellfun(@isempty, woman_code);
valid_week = week_parse_ok & week >= 0 & week <= 45;
valid_bmi = isfinite(bmi) & bmi >= 10 & bmi <= 60;
valid_anthropometry = isfinite(height_cm) & height_cm >= 100 & height_cm <= 220 & ...
    isfinite(weight_kg) & weight_kg >= 30 & weight_kg <= 250;
valid_y = isfinite(y_prop) & y_prop >= 0 & y_prop <= 1;
valid_sequence = isfinite(raw_reads) & raw_reads > 0 & ...
    isfinite(unique_reads) & unique_reads > 0 & ...
    isfinite(mapping_ratio) & mapping_ratio >= 0 & mapping_ratio <= 1 & ...
    isfinite(duplicate_ratio) & duplicate_ratio >= 0 & duplicate_ratio <= 1 & ...
    isfinite(filtered_ratio) & filtered_ratio >= 0 & filtered_ratio <= 1;
row_valid = valid_id & valid_week & valid_bmi & valid_anthropometry & valid_y & valid_sequence;

gc_ok = isfinite(gc_content) & gc_content >= 0.40 & gc_content <= 0.60;
routine_week = week >= 10 & week <= 25;

valid_y_values = y_prop(isfinite(y_prop));
q = prctile(valid_y_values, [25, 75]);
y_iqr = q(2) - q(1);
y_low_fence = q(1) - 1.5 * y_iqr;
y_high_fence = q(2) + 1.5 * y_iqr;
y_statistical_extreme = y_prop < y_low_fence | y_prop > y_high_fence;

unique_weeks_per_woman = zeros(n_women, 1);
age_varies_by_woman = false(n_women, 1);
height_varies_by_woman = false(n_women, 1);
lmp_varies_by_woman = false(n_women, 1);
for j = 1:n_women
    idx = find(woman_id == j);
    unique_weeks_per_woman(j) = numel(unique(week_days(idx)));
    age_values = age(idx);
    age_values = age_values(isfinite(age_values));
    age_varies_by_woman(j) = numel(unique(age_values)) > 1;
    height_values = height_cm(idx);
    height_values = height_values(isfinite(height_values));
    height_varies_by_woman(j) = numel(unique(height_values)) > 1;
    nonempty_lmp = lmp_text(idx);
    nonempty_lmp = nonempty_lmp(~cellfun(@isempty, nonempty_lmp));
    lmp_varies_by_woman(j) = numel(unique(nonempty_lmp)) > 1;
end

[same_week_keys, ~, same_week_group] = unique([woman_id, week_days], 'rows');
same_week_counts = accumarray(same_week_group, 1, [size(same_week_keys, 1), 1]);
same_week_groups_n = sum(same_week_counts > 1);
same_week_rows_n = sum(same_week_counts(same_week_counts > 1));

[same_day_week_keys, ~, same_day_week_group] = unique( ...
    [woman_id, detection_date, week_days], 'rows');
same_day_week_counts = accumarray(same_day_week_group, 1, ...
    [size(same_day_week_keys, 1), 1]);
same_day_week_groups_n = sum(same_day_week_counts > 1);
same_day_week_rows_n = sum(same_day_week_counts(same_day_week_counts > 1));

[draw_keys, ~, draw_group] = unique([woman_id, draw_count], 'rows');
n_draw_groups = size(draw_keys, 1);
draw_group_size = accumarray(draw_group, 1, [n_draw_groups, 1]);
draw_week_conflict = false(n_draw_groups, 1);
for g = 1:n_draw_groups
    idx = find(draw_group == g & row_valid);
    if ~isempty(idx)
        draw_week_conflict(g) = numel(unique(week_days(idx))) > 1;
    end
end

issue = repmat({'none'}, n, 1);
treatment = repmat({'retain_main'}, n, 1);
reason = repmat({'valid_for_primary_analysis'}, n, 1);
for i = 1:n
    g = draw_group(i);
    if ~row_valid(i)
        issue{i} = append_token(issue{i}, 'invalid_required_field_or_range');
        treatment{i} = 'exclude_invalid_record';
        reason{i} = 'identifier_week_bmi_anthropometry_y_or_sequence_field_invalid';
    end
    if draw_group_size(g) > 1
        issue{i} = append_token(issue{i}, 'repeated_test_same_woman_draw');
        treatment{i} = append_token(treatment{i}, 'aggregate_draw_level_median');
        reason{i} = append_token(reason{i}, 'avoid_pseudoreplication_of_same_draw');
    end
    if draw_week_conflict(g)
        issue{i} = append_token(issue{i}, 'conflicting_week_within_same_draw');
        treatment{i} = append_token(treatment{i}, 'exclude_draw_group');
        reason{i} = append_token(reason{i}, 'gestational_age_conflict_not_resolved_by_imputation');
    end
    if ~gc_ok(i)
        issue{i} = append_token(issue{i}, 'gc_outside_0.40_0.60');
        treatment{i} = append_token(treatment{i}, 'retain_main_exclude_gc_sensitivity');
        reason{i} = append_token(reason{i}, 'quality_warning_is_common_and_not_an_impossible_value');
    end
    if ~routine_week(i)
        issue{i} = append_token(issue{i}, 'outside_10_25_week_window');
        treatment{i} = append_token(treatment{i}, 'retain_main_exclude_window_sensitivity');
        reason{i} = append_token(reason{i}, 'question_1_relationship_uses_observed_range');
    end
    if bmi_abs_diff(i) > 0.001
        issue{i} = append_token(issue{i}, 'reported_recomputed_bmi_difference_gt_0.001');
        treatment{i} = append_token(treatment{i}, 'retain_reported_bmi_check_sensitivity');
        reason{i} = append_token(reason{i}, 'maximum_difference_below_material_threshold_0.01');
    end
    if y_statistical_extreme(i)
        issue{i} = append_token(issue{i}, 'y_outside_1.5_iqr_fence');
        treatment{i} = append_token(treatment{i}, 'retain_main_influence_diagnostic');
        reason{i} = append_token(reason{i}, 'plausible_proportion_not_deleted_by_outcome_value');
    end
    if age_varies_by_woman(woman_id(i))
        issue{i} = append_token(issue{i}, 'age_varies_within_woman_code');
        treatment{i} = append_token(treatment{i}, 'retain_not_primary_predictor');
        reason{i} = append_token(reason{i}, 'age_is_not_in_primary_question_1_model');
    end
    if height_varies_by_woman(woman_id(i))
        issue{i} = append_token(issue{i}, 'height_varies_within_woman_code');
        treatment{i} = append_token(treatment{i}, 'retain_flag_height_weight_sensitivity');
        reason{i} = append_token(reason{i}, 'reported_bmi_remains_primary_predictor');
    end
    if lmp_varies_by_woman(woman_id(i))
        issue{i} = append_token(issue{i}, 'lmp_varies_within_woman_code');
        treatment{i} = append_token(treatment{i}, 'retain_not_used_for_week_reconstruction');
        reason{i} = append_token(reason{i}, 'reported_gestational_age_is_primary_time_variable');
    end
end

keep_group = false(n_draw_groups, 1);
main_woman_id = NaN(n_draw_groups, 1);
main_draw_count = NaN(n_draw_groups, 1);
main_week = NaN(n_draw_groups, 1);
main_bmi = NaN(n_draw_groups, 1);
main_bmi_recomputed = NaN(n_draw_groups, 1);
main_age = NaN(n_draw_groups, 1);
main_height = NaN(n_draw_groups, 1);
main_weight = NaN(n_draw_groups, 1);
main_y_prop = NaN(n_draw_groups, 1);
main_gc = NaN(n_draw_groups, 1);
main_mapping = NaN(n_draw_groups, 1);
main_duplicate = NaN(n_draw_groups, 1);
main_filtered = NaN(n_draw_groups, 1);
main_raw_reads = NaN(n_draw_groups, 1);
main_technical_replicates = NaN(n_draw_groups, 1);
main_source_row_min = NaN(n_draw_groups, 1);
main_source_row_max = NaN(n_draw_groups, 1);

for g = 1:n_draw_groups
    idx = find(draw_group == g & row_valid);
    if isempty(idx) || draw_week_conflict(g)
        continue;
    end
    keep_group(g) = true;
    main_woman_id(g) = draw_keys(g, 1);
    main_draw_count(g) = draw_keys(g, 2);
    main_week(g) = median(week(idx));
    main_bmi(g) = median(bmi(idx));
    main_bmi_recomputed(g) = median(bmi_recomputed(idx));
    main_age(g) = median(age(idx));
    main_height(g) = median(height_cm(idx));
    main_weight(g) = median(weight_kg(idx));
    main_y_prop(g) = median(y_prop(idx));
    main_gc(g) = median(gc_content(idx));
    main_mapping(g) = median(mapping_ratio(idx));
    main_duplicate(g) = median(duplicate_ratio(idx));
    main_filtered(g) = median(filtered_ratio(idx));
    main_raw_reads(g) = median(raw_reads(idx));
    main_technical_replicates(g) = numel(idx);
    main_source_row_min(g) = min(original_excel_row(idx));
    main_source_row_max(g) = max(original_excel_row(idx));
end

main_woman_id = main_woman_id(keep_group);
main_draw_count = main_draw_count(keep_group);
main_week = main_week(keep_group);
main_bmi = main_bmi(keep_group);
main_bmi_recomputed = main_bmi_recomputed(keep_group);
main_age = main_age(keep_group);
main_height = main_height(keep_group);
main_weight = main_weight(keep_group);
main_y_prop = main_y_prop(keep_group);
main_gc = main_gc(keep_group);
main_mapping = main_mapping(keep_group);
main_duplicate = main_duplicate(keep_group);
main_filtered = main_filtered(keep_group);
main_raw_reads = main_raw_reads(keep_group);
main_technical_replicates = main_technical_replicates(keep_group);
main_source_row_min = main_source_row_min(keep_group);
main_source_row_max = main_source_row_max(keep_group);

main_n = numel(main_week);
draw_id = (1:main_n)';
main_y_pct = 100 .* main_y_prop;
main_gc_ok = main_gc >= 0.40 & main_gc <= 0.60;
main_routine_week = main_week >= 10 & main_week <= 25;
main_woman_code = woman_codes(main_woman_id);

MainTable = table(draw_id, main_woman_id, main_woman_code, main_draw_count, ...
    main_week, main_bmi, main_bmi_recomputed, main_age, main_height, ...
    main_weight, main_y_prop, main_y_pct, main_gc, main_mapping, ...
    main_duplicate, main_filtered, main_raw_reads, main_technical_replicates, ...
    main_source_row_min, main_source_row_max, main_gc_ok, main_routine_week, ...
    'VariableNames', {'draw_id', 'woman_id', 'woman_code', 'draw_count', ...
    'week', 'bmi', 'bmi_recomputed', 'age', 'height_cm', 'weight_kg', ...
    'y_prop', 'y_pct', 'gc_content', 'mapping_ratio', 'duplicate_ratio', ...
    'filtered_ratio', 'raw_reads', 'technical_replicates', 'source_row_min', ...
    'source_row_max', 'gc_ok', 'routine_week_10_25'});
writetable(MainTable, [clean_dir '/q1_main_draw_level.csv']);

RecordTable = table(original_excel_row, sample_no, woman_id, woman_code, ...
    detection_date, draw_count, week_raw, week, week_integer, week_day, ...
    week_parse_ok, bmi, bmi_recomputed, bmi_abs_diff, age, height_cm, ...
    weight_kg, y_prop, y_pct, y_z, gc_content, mapping_ratio, ...
    duplicate_ratio, filtered_ratio, raw_reads, unique_reads, row_valid, ...
    gc_ok, routine_week, y_statistical_extreme, draw_group, ...
    draw_week_conflict(draw_group), ...
    'VariableNames', {'original_excel_row', 'sample_no', 'woman_id', ...
    'woman_code', 'detection_date', 'draw_count', 'week_raw', 'week', ...
    'week_integer', 'week_day', 'week_parse_ok', 'bmi', 'bmi_recomputed', ...
    'bmi_abs_diff', 'age', 'height_cm', 'weight_kg', 'y_prop', 'y_pct', ...
    'y_z', 'gc_content', 'mapping_ratio', 'duplicate_ratio', ...
    'filtered_ratio', 'raw_reads', 'unique_reads', 'row_valid', 'gc_ok', ...
    'routine_week_10_25', 'y_statistical_extreme', 'draw_group', ...
    'draw_week_conflict'});
writetable(RecordTable, [clean_dir '/q1_record_level.csv']);

CleaningLog = table(original_excel_row, sample_no, woman_code, issue, ...
    treatment, reason, ...
    'VariableNames', {'original_excel_row', 'sample_no', 'woman_code', ...
    'issue', 'treatment', 'reason'});
writetable(CleaningLog, [clean_dir '/cleaning_log.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

WomanLookup = table((1:n_women)', woman_codes, records_per_woman, ...
    unique_weeks_per_woman, age_varies_by_woman, height_varies_by_woman, ...
    lmp_varies_by_woman, ...
    'VariableNames', {'woman_id', 'woman_code', 'raw_records', ...
    'unique_gestational_weeks', 'age_varies', 'height_varies', 'lmp_varies'});
writetable(WomanLookup, [clean_dir '/woman_lookup.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

repeat_values = unique(records_per_woman);
repeat_frequencies = zeros(size(repeat_values));
for j = 1:numel(repeat_values)
    repeat_frequencies(j) = sum(records_per_woman == repeat_values(j));
end
RepeatTable = table(repeat_values, repeat_frequencies, ...
    'VariableNames', {'records_per_woman', 'number_of_women'});
writetable(RepeatTable, [result_dir '/repeat_distribution.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

metrics = {
    'raw_records'; 'unique_women'; 'women_with_1_record'; 'women_with_2_records';
    'women_with_3_records'; 'women_with_4plus_records'; 'unique_woman_draw_groups';
    'same_draw_repeat_groups'; 'rows_in_same_draw_repeat_groups';
    'same_draw_week_conflict_groups'; 'same_woman_week_repeat_groups';
    'rows_in_same_woman_week_repeat_groups'; 'same_day_week_repeat_groups';
    'rows_in_same_day_week_repeat_groups'; 'missing_y'; 'impossible_y_lt0_or_gt1';
    'y_1_5_iqr_extremes'; 'missing_or_unparsed_week'; 'week_outside_10_25_records';
    'gc_outside_0_40_0_60_records'; 'sequence_field_failure_records';
    'bmi_difference_gt_0_001_records'; 'bmi_difference_gt_0_01_records';
    'women_with_age_variation'; 'women_with_height_variation';
    'women_with_lmp_variation'; 'main_draw_level_records';
    'main_draw_level_women'; 'gc_sensitivity_records';
    'routine_week_sensitivity_records'; 'y_min_proportion'; 'y_max_proportion';
    'week_min'; 'week_max'; 'bmi_max_abs_difference'
    };
values = [
    n; n_women; sum(records_per_woman == 1); sum(records_per_woman == 2);
    sum(records_per_woman == 3); sum(records_per_woman >= 4); n_draw_groups;
    sum(draw_group_size > 1); sum(draw_group_size(draw_group_size > 1));
    sum(draw_week_conflict); same_week_groups_n; same_week_rows_n;
    same_day_week_groups_n; same_day_week_rows_n; sum(~isfinite(y_prop));
    sum(isfinite(y_prop) & (y_prop < 0 | y_prop > 1)); sum(y_statistical_extreme);
    sum(~week_parse_ok); sum(~routine_week); sum(~gc_ok); sum(~valid_sequence);
    sum(bmi_abs_diff > 0.001); sum(bmi_abs_diff > 0.01);
    sum(age_varies_by_woman); sum(height_varies_by_woman);
    sum(lmp_varies_by_woman); main_n; numel(unique(main_woman_id));
    sum(main_gc_ok); sum(main_routine_week); min(valid_y_values);
    max(valid_y_values); min(week); max(week); max(bmi_abs_diff)
    ];
definitions = repmat({'computed_from_official_male_fetus_sheet'}, numel(metrics), 1);
AuditTable = table(metrics, values, definitions, ...
    'VariableNames', {'metric', 'value', 'definition'});
writetable(AuditTable, [result_dir '/data_audit.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

variables = {'sample_no'; 'woman_code'; 'age'; 'height_cm'; 'weight_kg'; ...
    'last_menstrual_period'; 'ivf_method'; 'detection_date'; 'draw_count'; ...
    'week'; 'bmi'; 'bmi_recomputed'; 'raw_reads'; 'mapping_ratio'; ...
    'duplicate_ratio'; 'unique_reads'; 'gc_content'; 'y_z'; 'y_prop'; ...
    'y_pct'; 'filtered_ratio'; 'technical_replicates'; 'gc_ok'; ...
    'routine_week_10_25'};
source_columns = {'A'; 'B'; 'C'; 'D'; 'E'; 'F'; 'G'; 'H'; 'I'; 'J'; ...
    'K'; 'D,E'; 'L'; 'M'; 'N'; 'O'; 'P'; 'U'; 'V'; 'V'; 'AA'; ...
    'derived from B and I'; 'P'; 'J'};
units = {'identifier'; 'identifier'; 'years'; 'cm'; 'kg'; 'date'; ...
    'category'; 'date'; 'count'; 'weeks'; 'kg/m^2'; 'kg/m^2'; 'reads'; ...
    'proportion'; 'proportion'; 'reads'; 'proportion'; 'z-score'; ...
    'proportion'; 'percentage points'; 'proportion'; 'count'; 'logical'; 'logical'};
missing_count = [sum(~isfinite(sample_no)); sum(cellfun(@isempty, woman_code)); ...
    sum(~isfinite(age)); sum(~isfinite(height_cm)); sum(~isfinite(weight_kg)); ...
    sum(cellfun(@isempty, lmp_text)); sum(cellfun(@isempty, ivf_text)); ...
    sum(~isfinite(detection_date)); sum(~isfinite(draw_count)); ...
    sum(~isfinite(week)); sum(~isfinite(bmi)); sum(~isfinite(bmi_recomputed)); ...
    sum(~isfinite(raw_reads)); sum(~isfinite(mapping_ratio)); ...
    sum(~isfinite(duplicate_ratio)); sum(~isfinite(unique_reads)); ...
    sum(~isfinite(gc_content)); sum(~isfinite(y_z)); sum(~isfinite(y_prop)); ...
    sum(~isfinite(y_pct)); sum(~isfinite(filtered_ratio)); 0; 0; 0];
model_use = {'no_audit_only'; 'yes_random_effect_group'; 'no_audit_only'; ...
    'yes_sensitivity_only'; 'yes_sensitivity_only'; 'no_audit_only'; ...
    'no_audit_only'; 'no_audit_only'; 'no_aggregation_key'; ...
    'yes_primary_predictor'; 'yes_primary_predictor'; ...
    'yes_sensitivity_predictor'; 'no_quality_audit'; 'no_quality_audit'; ...
    'no_quality_audit'; 'no_quality_audit'; 'no_quality_sensitivity_filter'; ...
    'no_quality_audit'; 'yes_source_outcome'; 'yes_modeled_outcome'; ...
    'no_quality_audit'; 'no_audit_field'; 'no_sensitivity_filter'; ...
    'no_sensitivity_filter'};
roles = {'row identifier'; 'cluster key'; 'candidate covariate audit'; ...
    'alternative body-size predictor'; 'alternative body-size predictor'; ...
    'consistency audit'; 'candidate covariate audit'; 'repeat audit'; ...
    'draw-level aggregation key'; 'primary predictor'; 'primary predictor'; ...
    'sensitivity predictor'; 'sequence quality audit'; 'sequence quality audit'; ...
    'sequence quality audit'; 'sequence quality audit'; 'quality flag'; ...
    'sequence quality audit'; 'source outcome'; 'modeled outcome'; ...
    'sequence quality audit'; 'audit field'; 'sensitivity filter'; ...
    'sensitivity filter'};
processing = {'preserved'; 'preserved and integer encoded'; 'range audited'; ...
    'range audited'; 'range audited'; 'preserved as text'; 'preserved as text'; ...
    'converted to serial date key'; 'preserved'; 'parsed from weeks and days'; ...
    'reported value retained'; 'weight/(height/100)^2'; 'positive range checked'; ...
    'range checked 0 to 1'; 'range checked 0 to 1'; 'positive range checked'; ...
    'flagged outside 0.40 to 0.60'; 'preserved'; 'range checked 0 to 1'; ...
    '100*y_prop'; 'range checked 0 to 1'; ...
    'median aggregation within woman and draw count'; ...
    'not an automatic main-cohort exclusion'; ...
    'not an automatic main-cohort exclusion'};
DictionaryTable = table(variables, source_columns, units, missing_count, ...
    model_use, roles, processing, ...
    'VariableNames', {'variable', 'source_column', 'unit', 'missing_count', ...
    'model_use', 'analysis_role', 'processing'});
writetable(DictionaryTable, [result_dir '/data_dictionary.tsv'], ...
    'FileType', 'text', 'Delimiter', 'tab');

fprintf('unique_women=%d\n', n_women);
fprintf('same_draw_repeat_groups=%d\n', sum(draw_group_size > 1));
fprintf('same_draw_week_conflict_groups=%d\n', sum(draw_week_conflict));
fprintf('main_draw_level_records=%d\n', main_n);
fprintf('main_draw_level_women=%d\n', numel(unique(main_woman_id)));
fprintf('gc_sensitivity_records=%d\n', sum(main_gc_ok));
fprintf('routine_week_sensitivity_records=%d\n', sum(main_routine_week));
fprintf('PREPROCESSING_PASS\n');
