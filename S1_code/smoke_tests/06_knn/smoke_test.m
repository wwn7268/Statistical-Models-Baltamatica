clear;
clc;

Xtrain = [0 0; 0.2 0.1; 1 1; 1.2 0.9];
ytrain = [10; 10; 20; 20];
Xtest = [0.1 0.0; 1.1 1.0];

[predicted, scores, classes] = ...
    knn_predict_bex_c(Xtrain, ytrain, Xtest, 3, 1);

if predicted(1) ~= 10 || predicted(2) ~= 20 || ...
        max(abs(sum(scores, 2) - 1)) > 1e-12
    error('KNN smoke test failed.');
end

fprintf('SMOKE_PASS 06 KNN\n');
fprintf('predictions = %.0f %.0f\n', predicted(1), predicted(2));
