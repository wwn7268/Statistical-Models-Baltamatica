function x = cellnum(v)
% Convert one xlsread raw cell to a scalar double without silent imputation.
if isempty(v)
    x = NaN;
elseif isnumeric(v)
    x = double(v(1));
else
    s = strtrim(char(string(v)));
    if isempty(s)
        x = NaN;
    else
        x = str2double(s);
    end
end
end
