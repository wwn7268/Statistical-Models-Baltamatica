function out = append_token(current, token)
% Add one pipe-delimited audit token.
if isempty(current) || strcmp(current, 'none')
    out = token;
else
    out = [current '|' token];
end
end
