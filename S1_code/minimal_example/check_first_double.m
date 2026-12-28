clear;
a = first_double([3.25, 5; -4, 8]);
if a ~= 3.25
    error('Expected the first entry of the matrix.');
end
rejected = false;
try
    invalid = first_double([]);
catch
    rejected = true;
end
if ~rejected
    error('Expected an empty input to be rejected.');
end
fprintf('FIRST_DOUBLE_PASS: first value %.2f, empty array rejected.\n', a);
