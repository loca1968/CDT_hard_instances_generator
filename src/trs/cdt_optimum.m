function [pstar, xstar, Xloc,Floc,updated] = cdt_optimum(Q, c, H, h, K, X0)
% X0  (optional) n x m matrix of extra starting points, e.g. the candidates
%     of punti_iniziali: far more effective than random starts.
if nargin < 5 || isempty(K), K = 400; end
if nargin < 6, X0 = []; end
n = numel(c);
L = chol(H);
f  = @(x) x'*Q*x + c'*x;
nl = @(x) deal([x'*x - 1; (x-h)'*H*(x-h) - 1], []);
opt = optimoptions('fmincon','Display','off','Algorithm','sqp', ...
                   'OptimalityTolerance',1e-14,'StepTolerance',1e-14);
pstar = inf;  xstar = [];  Xloc = [];  Floc = [];
st = RandStream('twister','Seed',0);        % private stream: does not touch the global rand
updated=0;
% starting points: the supplied ones first, then the random ones
for k = 0:K
    if k == 0
        if isempty(X0), continue, end
        Y = X0;
    else
        u = randn(st, n, 1);  u = u/norm(u);
        if mod(k,2) == 0
            Y = h + (L \ u)*rand(st)^(1/n);
        else
            Y = u*rand(st)^(1/n);
        end
        if norm(Y) > 1, Y = 0.999*Y/norm(Y); end
    end
    for j = 1:size(Y,2)
        [x, fv, fl] = fmincon(f, Y(:,j), [], [], [], [], [], [], nl, opt);
        if fl <= 0 || x'*x > 1+1e-9 || (x-h)'*H*(x-h) > 1e-9 + 1, continue, end
        % accumulate if it is a new local minimizer
        nuovo = true;
        for q = 1:size(Xloc,2)
            if norm(x - Xloc(:,q)) < 1e-5, nuovo = false; break, end
        end
        if nuovo, Xloc(:,end+1) = x;  Floc(end+1) = fv; end %#ok<AGROW>
       if fv < pstar
            if fv < pstar - 1e-5*abs(pstar), updated = k; end
            pstar = fv;  xstar = x;
       end
    end
    if k > 0 && isfinite(pstar) && (k - updated) >= 8, break; end
end
% sort the local minimizers by increasing value
if ~isempty(Floc)
    [Floc, ord] = sort(Floc);
    Xloc = Xloc(:, ord);
end
end
