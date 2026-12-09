function [week_value, week_integer, day_integer, ok] = parse_gestational_age(v)
% Parse values such as 12w+3 or 13w into continuous gestational weeks.
s = lower(strtrim(celltext(v)));
week_value = NaN;
week_integer = NaN;
day_integer = NaN;
ok = false;

wpos = strfind(s, 'w');
if isempty(wpos)
    return;
end

week_integer = str2double(strtrim(s(1:wpos(1)-1)));
pluspos = strfind(s, '+');
if isempty(pluspos)
    day_integer = 0;
else
    day_integer = str2double(strtrim(s(pluspos(1)+1:end)));
end

ok = isfinite(week_integer) && isfinite(day_integer) && ...
    week_integer >= 0 && day_integer >= 0 && day_integer <= 6;
if ok
    week_value = week_integer + day_integer / 7;
end
end
