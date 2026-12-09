function s = celltext(v)
% Convert one xlsread raw cell to trimmed text for identifiers and audit keys.
if isempty(v)
    s = '';
elseif ischar(v)
    s = strtrim(v);
elseif isnumeric(v)
    if isempty(v) || isnan(v(1))
        s = '';
    else
        s = sprintf('%.15g', double(v(1)));
    end
else
    s = strtrim(char(string(v)));
end
end
