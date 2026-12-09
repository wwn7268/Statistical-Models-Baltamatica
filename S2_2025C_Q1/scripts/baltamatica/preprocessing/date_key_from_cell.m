function key = date_key_from_cell(v)
% Normalize common yyyymmdd and yyyy/mm/dd representations to a numeric key.
key = NaN;
if isempty(v)
    return;
end
if isnumeric(v)
    x = double(v(1));
    if isfinite(x) && x >= 10000000
        key = round(x);
    else
        key = x;
    end
    return;
end

s = celltext(v);
s = strrep(s, '/', '');
s = strrep(s, '-', '');
s = strrep(s, '.', '');
s = strrep(s, ' ', '');
if numel(s) >= 8
    key = str2double(s(1:8));
else
    key = str2double(s);
end
end
