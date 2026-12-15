function e = estremo(lam, mask)
% right endpoint of the first interval of validity starting from lambda = 0;
% NaN if the condition holds to the end of the grid
i = find(~mask, 1, 'first');
if isempty(i), e = NaN; else, e = lam(max(i-1,1)); end
end
