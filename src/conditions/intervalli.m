function s = intervalli(lam, mask)
i = find(mask);
if isempty(i), s = 'empty'; return; end
d = find(diff(i) > 1);
a = [i(1); i(d+1)];  b = [i(d); i(end)];
s = '';
for k = 1:numel(a)
    s = [s sprintf('[%.5f,%.5f]', lam(a(k)), lam(b(k)))]; %#ok<AGROW>
    if k < numel(a), s = [s ' U ']; end %#ok<AGROW>
end
end

% =========================================================================
