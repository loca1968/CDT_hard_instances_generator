function s = fmt(x)
if isnan(x), s = 'beyond the grid'; else, s = sprintf('%.6f', x); end
end
