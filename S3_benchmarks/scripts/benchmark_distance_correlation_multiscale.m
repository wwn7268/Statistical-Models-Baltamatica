clear;
clc;

data = readmatrix('distance_correlation_nonlinear_2500.csv');
sizes = [500, 1000, 2500];
trial_counts = [500, 250, 100];
warmup_trials = 5;

raw = zeros(sum(trial_counts), 8);
row = 0;

for size_index = 1:length(sizes)
    n = sizes(size_index);
    x = data(1:n, 1);
    y = data(1:n, 2);

    for warmup = 1:warmup_trials
        [warm_dcor, warm_dcov2] = distance_correlation_bex_c(x, y);
    end

    for trial = 1:trial_counts(size_index)
        tic;
        [dcor_value, dcov2, dvarx2, dvary2] = ...
            distance_correlation_bex_c(x, y);
        elapsed = toc;
        row = row + 1;
        raw(row, :) = [ ...
            n, trial, elapsed, dcor_value, ...
            dcov2, dvarx2, dvary2, 1 ...
        ];
    end
end

file_id = fopen('distance_correlation_bex_multiscale_raw.csv', 'w');
for output_row = 1:size(raw, 1)
    fprintf(file_id, '%.0f,%.0f,%.17g,%.17g,%.17g,%.17g,%.17g,%.0f\n', ...
        raw(output_row, 1), raw(output_row, 2), ...
        raw(output_row, 3), raw(output_row, 4), ...
        raw(output_row, 5), raw(output_row, 6), ...
        raw(output_row, 7), raw(output_row, 8));
end
fclose(file_id);
fprintf('Distance-correlation multiscale C-BEX benchmark complete.\n');
