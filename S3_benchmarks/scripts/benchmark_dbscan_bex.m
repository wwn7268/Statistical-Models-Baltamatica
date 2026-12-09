clear;
clc;

X = readmatrix('dbscan_data.csv');
epsilon = 0.08;
minimum_points = 10;
warmups = 5;
trials = 20;

fid = fopen('dbscan_ready.marker', 'w');
fprintf(fid, 'data loaded\n');
fclose(fid);
pause(2);

for trial = 1:warmups
    [labels, cluster_count, core_mask] = ...
        dbscan_bex_c(X, epsilon, minimum_points);
end

times = zeros(trials, 1);
for trial = 1:trials
    tic;
    [labels, cluster_count, core_mask] = ...
        dbscan_bex_c(X, epsilon, minimum_points);
    times(trial) = toc;
end

writematrix(times, 'dbscan_bex_times.csv');
writematrix(labels, 'dbscan_bex_labels.csv');
writematrix( ...
    [cluster_count; sum(labels == 0); sum(core_mask); ...
     mean(times); median(times); std(times)], ...
    'dbscan_bex_result.csv');

fprintf('DBSCAN_BEX_DONE\n');
fprintf('mean=%.12f median=%.12f std=%.12f\n', ...
    mean(times), median(times), std(times));
fprintf('clusters=%.0f noise=%.0f core=%.0f\n', ...
    cluster_count, sum(labels == 0), sum(core_mask));
