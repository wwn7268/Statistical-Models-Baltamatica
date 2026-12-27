function values = summary_vector(x)
x = x(isfinite(x));
q = prctile(x, [25, 50, 75]);
values = [numel(x), mean(x), std(x), min(x), q(1), q(2), q(3), max(x)];
end
