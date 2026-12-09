clear;
clc;

data = readmatrix('lasso_data.csv');
X = data(:, 1:80);
y = data(:, 81);

lambda = 0.05;
max_iterations = 5000;
tolerance = 1e-8;
warmups = 5;
trials = 20;

fid = fopen('lasso_ready.marker', 'w');
fprintf(fid, 'data loaded\n');
fclose(fid);
pause(2);

for trial = 1:warmups
    [beta, intercept, fitted, objective, iterations] = ...
        lasso_cd_bex_c( ...
            X, y, lambda, max_iterations, tolerance, 0);
end

times = zeros(trials, 1);
for trial = 1:trials
    tic;
    [beta, intercept, fitted, objective, iterations] = ...
        lasso_cd_bex_c( ...
            X, y, lambda, max_iterations, tolerance, 0);
    times(trial) = toc;
end

writematrix(times, 'lasso_bex_times.csv');
fid = fopen('lasso_bex_result.csv', 'w');
for index = 1:80
    fprintf(fid, '%.17g\n', beta(index));
end
fprintf(fid, '%.17g\n', intercept);
fprintf(fid, '%.17g\n', objective);
fprintf(fid, '%.17g\n', iterations);
fclose(fid);

fprintf('LASSO_BEX_DONE\n');
fprintf('mean=%.12f median=%.12f std=%.12f\n', ...
    mean(times), median(times), std(times));
fprintf('objective=%.12f iterations=%.0f\n', ...
    objective, iterations);
