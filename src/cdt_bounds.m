function R = cdt_bounds(opts)
%CDT_BOUNDS  Driver for the numerical experiments on hard CDT instances.
%
% Problem:    min x'Qx + c'x   s.t.  ||x||^2 <= 1,  ||diag(a)x + b||^2 <= 1
% equivalently  (x-h)'H(x-h) <= 1  with  H = diag(a)^2,  h = -b./a.
%
%   R = cdt_bounds(opts)
%
% OPTS  struct; every field is optional, defaults in brackets.
%
%   mode      'A'   instances of Algorithm 1, both constraints active  ['A']
%             'B'   Case B in R^n, ellipsoidal constraint inactive
%             'Bn'  Case B in R^n, spherical constraint inactive
%             '2'   freshly generated instances in R^2
%             'N2'  the twenty published instances with n = 2
%             'N5'  the three published instances with n = 5
%   n         dimension; ignored by '2', 'N2' and 'N5'                   [50]
%   numtest   number of instances to evaluate                            [50]
%   seed      master seed. A single RandStream is built from it and handed
%             to the generators, which otherwise seed themselves from the
%             clock: with a seed the run is REPRODUCIBLE. Pass [] for the
%             clock-seeded behaviour of the version used for the paper.
%                                                                    [123456]
%   log       diary file; '' disables the diary       ['Results_bound.txt']
%   save      .mat file receiving R; '' disables it                      ['']
%   lifting   compute the lifted (beta) bound                             [1]
%   sep       compute the SEP bound                                       [0]
%   oneCut    compute lb_1cut                                             [1]
%   twoCut    compute lb_2cut                                             [1]
%   socrlt    compute the SOC-RLT bound                                   [0]
%   swap      also compute the cut bounds and k* with the other constraint
%             dualized (Remark on the orientation)                        [0]
%   elleMode  'snopt' reproduces the version used for the paper: the lower
%             bound 'elle' feeding lambdamax comes from YALMIP/SNOPT, which
%             also draws from the global random stream.
%             'trs'   computes the same quantity exactly with TRS_GLOBAL and
%             removes the SNOPT dependency. Both give a valid bound, but the
%             two modes do NOT produce the same instance sequence, because
%             'snopt' consumes random numbers.                      ['snopt']
%   nStart    rounds of random starting points in the multistart. The default
%             is the value behind the multistart timings reported in the
%             paper. CDT_OPTIMUM draws from a private stream with a fixed
%             seed, so raising it only adds candidates: raise it if the run
%             reports instances discarded for want of a feasible point, or to
%             double check an optimum.                                  [10]
%
% OUTPUT
%   R   struct array with one entry per evaluated instance: the data, the
%       bounds, the outcome of the k* tests and the timings.
%
% The scripts under experiments/ call this function with the options that
% reproduce each table of the paper; see docs/REPRODUCING.md.

if nargin < 1 || isempty(opts), opts = struct(); end
def = struct('mode','A','n',50,'numtest',50,'seed',123456, ...
             'log','Results_bound.txt','save','', ...
             'lifting',1,'sep',0,'oneCut',1,'twoCut',1,'socrlt',0,'swap',0, ...
             'elleMode','snopt','nStart',10);
fn = fieldnames(def);
unknown = setdiff(fieldnames(opts), fn);
if ~isempty(unknown)
    error('cdt_bounds:unknownOption', 'unknown option(s): %s', strjoin(unknown', ', '));
end
for k = 1:numel(fn)
    if ~isfield(opts, fn{k}), opts.(fn{k}) = def.(fn{k}); end
end

% ---- logging the output to file ----------------------------------------
% diary captures everything that goes to the command window, fprintf calls
% included, without having to modify them one by one. The file is rewritten
% at every run; to append instead of overwriting, remove the delete.
nomeLog = opts.log;
if ~isempty(nomeLog)
    diary off;                                  % closes any session left open
    if exist(nomeLog, 'file'), delete(nomeLog); end
    diary(nomeLog);
    diary on;
    cleanupLog = onCleanup(@() diary('off')); %#ok<NASGU>  closes it on error too
end
fprintf('==== run of %s ====\n\n', datestr(now, 'yyyy-mm-dd HH:MM:SS'));

% ---- random streams -----------------------------------------------------
% stGen is passed to the generators. The global stream matters only for the
% 'snopt' branch computing elle, which draws n numbers per instance.
if isempty(opts.seed)
    stGen = RandStream('twister','Seed',sum(100*clock));
    rng('shuffle');
    fprintf('  seed: from the clock, run NOT reproducible\n');
else
    stGen = RandStream('twister','Seed',opts.seed);
    rng(opts.seed);
    fprintf('  seed: %d\n', opts.seed);
end

modo    = opts.mode;
numtest = opts.numtest;
n       = opts.n;
fprintf('  mode %s, test on dimension n = %d  \n\n\n', modo, n);
iter=0;
kN5 = 0;
kN2 = 0;
nEstrazioni = 0;
notExact=0;
numInf=0;

CompLift    = opts.lifting;
CompSEP     = opts.sep;
Comp1Cut    = opts.oneCut;
Comp2Cut    = opts.twoCut;
CompSOCRLT  = opts.socrlt;
CompScambio = opts.swap;

% ---- per-instance table returned to the caller --------------------------
R = struct('n',{},'mode',{},'pstar',{},'shor',{},'lb1cut',{},'lb2cut',{}, ...
           'lifting',{},'kinf',{},'kinf1',{},'ramo',{},'caso',{}, ...
           'tMultistart',{},'tDual',{},'tLb1cut',{},'tLb2cut',{}, ...
           'tLifting',{},'tCondizioni',{},'tCondizioni1',{}, ...
           'Q',{},'c',{},'H',{},'h',{},'xstar',{});

numFin=0;
for j=1:100
    gapFin(j)=0;
    gapInf(j)=0;
end
gapInfAverage=0;
gapFinAverage=0;
while (iter<=numtest)
    evaluated=1;
    % Quantities that may stay unset, depending on the flags and on which
    % branch is taken. They are reset at every iteration so that no value
    % can survive from the previous instance.
    lowbDual=NaN; lowbOptIneq=NaN; LowTwoOpt=NaN;
    vLift=NaN; vSep=NaN; vSoc=NaN;
    TimeMultistart=NaN; TimeLbDual=NaN; TimeLb1cut=NaN; TimeLb2cut=NaN;
    TimeLifting=NaN; TimeCondizioni=NaN; TimeCondizioni1=NaN;
    kinf=NaN; kinf1=NaN; casoIst='';
    infoC1 = struct('ramo','');

if strcmp(modo,'2')
    n = 2;
    [Q, c, H, h, xstarB, infoB] = genera_n2([], stGen);
    nEstrazioni = nEstrazioni + infoB.prove;
    if isempty(Q), evaluated = 0; continue; end
    c = c(:);  h = h(:);  q = c.';
    a = sqrt(diag(H));  b = -(a.*h);
    X0 = xstarB;
elseif strcmp(modo,'B')
    [Q, c, H, h, zB, infoB] = genera_casoB(n, [], stGen);
    nEstrazioni = nEstrazioni + infoB.prove;
    if isempty(Q), evaluated = 0; continue; end
    c = c(:);  h = h(:);  q = c.';
    a = sqrt(diag(H));  b = -(a.*h);
    X0 = zB;
elseif strcmp(modo,'Bn')
    [Q, c, H, h, zB, infoB] = genera_Bn_mirato(n, [], stGen);
    nEstrazioni = nEstrazioni + infoB.prove;
    if isempty(Q), evaluated = 0; continue; end
    c = c(:);  h = h(:);  q = c.';
    a = sqrt(diag(H));  b = -(a.*h);
    X0 = zB;
elseif strcmp(modo,'N5')
    n = 5;
    kN5 = kN5 + 1;
    if kN5 > 3, break; end
    [Q, c, H, h, X0] = istanze_n5(kN5);
    c = c(:);  h = h(:);  q = c.';
    a = sqrt(diag(H));  b = -(a.*h);
elseif strcmp(modo,'N2')
    n = 2;
    kN2 = kN2 + 1;
    if kN2 > 20, break; end
    [Q, c, H, h, X0, infoN2] = istanze_n2(kN2);
    c = c(:);  h = h(:);  q = c.';
    a = sqrt(diag(H));  b = -(a.*h);
    fprintf('\n  === instance n=2 number %d%s (Case %s, k* %s): expected lifting gap %.3e ===\n', ...
            kN2, ternary(infoN2.dagger,'+',''), infoN2.caso, infoN2.kstar, infoN2.gapRel);
else
    [Q, c, H, h, a, b, infoA] = genera_A(n, [], stGen);
    if isempty(Q), evaluated = 0; continue; end
    q = c.';
    nEstrazioni = nEstrazioni + infoA.prove;
end


c = c(:);  h = h(:);                       % must be columns

%%%%%%%%%%%%%%% Upper bound and value pstar --- BEGIN
tic
if strcmp(modo,'A')
    [X0, f0] = punti_iniziali(infoA.a1, infoA.b1, infoA.gamma, infoA.rho1, infoA.rho2, c);
end
% ---- extra candidates: local minimizers of the TRS on the BALL ONLY ----
% If a local minimizer of x'Qx+c'x on ||x||<=1 is feasible for E as well, it
% is a strong candidate; if it is the GLOBAL minimizer of the TRS, it is p*.
% Two observed cases escaped the multistart precisely because the optimum
% was of this kind (sphere active, ellipsoid inactive, mu1 = 0).

xgBall = trs_global(Q, c);
zBall  = trs_locale_non_globale(Q, c);
if ~isempty(xgBall) && xgBall'*xgBall <= 1+1e-9 && (xgBall-h)'*H*(xgBall-h) <= 1+1e-9
    X0 = [X0, xgBall];
end
if ~isempty(zBall) && zBall'*zBall <= 1+1e-9 && (zBall-h)'*H*(zBall-h) <= 1+1e-9
    X0 = [X0, zBall];
end
nStart = opts.nStart;
[pstar, xstar, Xloc,Floc,updated] = cdt_optimum(Q, c, H, h, nStart, X0);
%pstar
% fobj = @(x) x'*Q*x + c'*x;
% nl   = @(x) deal([x'*x - 1; (x-h)'*H*(x-h) - 1], []);
% opt  = optimoptions('fmincon','Display','off','Algorithm','sqp', ...
%                     'OptimalityTolerance',1e-14,'StepTolerance',1e-14);
% 
% %pstar = inf;  xstar = [];
% 
% for k = 1:size(X0,2)
%     [xx, ff, fl] = fmincon(fobj, X0(:,k), [], [], [], [], [], [], nl, opt);
%     if fl > 0 && xx'*xx <= 1+1e-9 && (xx-h)'*H*(xx-h) <= 1+1e-9 && ff < pstar
%         pstar = ff;  xstar = xx; 
%     end
% end

pstar
xstar'

upperbound=pstar;
if isempty(xstar) || ~isfinite(pstar)
    warning('iter %d: multistart found no feasible point (pstar = %g): instance discarded.', iter, pstar);
    evaluated = 0;  continue;
end
TimeMultistart=toc
%%%%%%%%%%%%%%% Upper bound and value pstar --- END


%%%% Lagrangian dual and rejection of the instances where it is exact --- BEGIN
tic
lamg = linspace(0, 5, 300);  pd = -inf;
for l = lamg
    xg = trs_global(Q + l*H, c - 2*l*(H*h));
    pd = max(pd, xg'*(Q+l*H)*xg + (c-2*l*(H*h))'*xg + l*(h'*H*h-1));
end
if pstar - pd < 1e-4 
    evaluated=0;
    continue; 
end
TimeLbDual=toc
%%%% Lagrangian dual and rejection of the instances where it is exact --- END

%%%% Reject instances whose ellipsoidal constraint is inactive

if ((xstar-h)'*H*(xstar-h)-1<-0.0001)
   evaluated=0;
   continue;
end
if (norm(xstar)>=0.9999999999)
    casoIst = 'A';
    fprintf('Spherical constraint active: Case A\n');
else
    casoIst = 'B';
    fprintf('Spherical constraint inactive: slack= %f. Case B  \n', 1-norm(xstar)^2);
    if strcmp(modo,'A')        % Algorithm 1 must deliver Case A: discard
        evaluated=0;
        continue;
    end
end
G=H; 
g=-2*(H*h)';
g0=1-h'*H*h;
tol1=0.00000000001;
tol3=0.0000000001;
tol2=0.00001;
tolopt=0.0001;
tol=0.00001;

% 'elle' is any valid lower bound on the ellipsoidal functional over the
% ball; it only enters lambdamax inside LB_OPTINEQ. The paper used a local
% solve through YALMIP/SNOPT, which also draws n random numbers per
% instance; 'trs' computes the same minimum exactly and uses no solver.
if strcmp(opts.elleMode,'snopt')
     y=sdpvar(n,1);
     FF=[y'*y<=1];
     obj2=y'*G*y+g*y;
     options1=sdpsettings('solver','snopt','usex0',1,'verbose',0,'cachesolvers',1);

        for jjj=1:n
                y0(jjj)=-0.5+rand();
        end

        somma=y0*y0';
        assign(y,y0'/somma);
        solvesdp(FF,obj2,options1);
        original1=double(obj2);

        elle=original1;
elseif strcmp(opts.elleMode,'trs')
        ye   = trs_global(G, g.');
        elle = ye.'*G*ye + g*ye;
else
        error('cdt_bounds:elleMode','elleMode must be ''snopt'' or ''trs''.');
end
    if (n>2)

        %%%%%%%%%%% Computation of Lb1cut --- BEGIN
        if (Comp1Cut)
            tic   
            [lowbOptIneq, zbar, lambdabar, vbar, lowbOneIneq, lowbDual,vprime, xprime, zprime, lambprime] = lb_optineq(Q, q, G, g, g0, n, elle, upperbound, tol, tol2, tol3, tolopt);
            TimeLb1cut=toc
        end
         %%%%%%%%%%% Computation of Lb1cut --- END

   %%%%%%%%%%% Computation of Lb2cut --- BEGIN

   if (Comp2Cut)
        tic
        if ((pstar-lowbOptIneq)>0.0001*abs(pstar))
           
        if isempty(vprime) || isempty(xprime) || isempty(zprime) || ~isfinite(lambprime)
            LowTwoOpt  = lowbOneIneq;      % nothing to refine: the one-cut bound stands
            LowTwoIneq = lowbOneIneq;
        else
            [LowTwoOpt, LowTwoIneq] = lb2opt_ineq(Q, q, G, g, g0, n, vprime, xprime, zprime, ...
                                                  lambprime, lowbOneIneq, upperbound, tol, tol1, tol2);
        end
            TimeLb2cut=TimeLb1cut+toc
        else
            LowTwoOpt=lowbOptIneq;
            TimeLb2cut=TimeLb1cut
        end
   end
   %%%%%%%%%%% Computation of Lb2cut --- END
   %%%%%%%%%%% Cut bounds with the OTHER constraint dualized --- BEGIN
   % The change of variables u = H^(1/2)(x-h) maps the ellipsoid onto the unit
   % ball and the ball onto an ellipsoid: the transformed instance is again of
   % the form  min u'Qs u + cs'u  s.t. ||u||^2<=1, (u-hs)'Hs(u-hs)<=1, but now
   % the dualized constraint is the image of the original BALL and the cuts are
   % tangent to it. The same routines therefore apply to the transformed data,
   % once the constant of the change of variables is added back.
   if (CompScambio)
       [Qs, cs, Hs, hs, costS, Hrad] = scambia_vincoli(Q, c, H, h);
       qs  = cs.';
       Gs  = Hs;   gs = -2*(Hs*hs).';   g0s = 1 - hs.'*Hs*hs;
       % same role as 'elle' in the direct orientation: minimum of the ellipsoidal
       % functional over the ball. Here through trs_global, which is exact and
       % consumes no random numbers, so the rng sequence is left untouched.
       ys    = trs_global(Gs, gs.');
       elleS = ys.'*Gs*ys + gs*ys;
       ubS   = upperbound - costS;        % p* in the transformed coordinates

       tic
       [lowbOptIneqS, zbarS, lambdabarS, vbarS, lowbOneIneqS, lowbDualS, ...
        vprimeS, xprimeS, zprimeS, lambprimeS] = ...
           lb_optineq(Qs, qs, Gs, gs, g0s, n, elleS, ubS, tol, tol2, tol3, tolopt);
       TimeLb1cutScambio = toc

       ShorScambio   = lowbDualS    + costS;
       lb1cutScambio = lowbOptIneqS + costS;

       tic
       if ((ubS - lowbOptIneqS) > 0.0001*abs(pstar))
           if isempty(vprimeS) || isempty(xprimeS) || isempty(zprimeS) || ~isfinite(lambprimeS)
               LowTwoOptS = lowbOneIneqS;       % nothing to refine
           else
               [LowTwoOptS, ~] = lb2opt_ineq(Qs, qs, Gs, gs, g0s, n, vprimeS, xprimeS, ...
                                             zprimeS, lambprimeS, lowbOneIneqS, ubS, ...
                                             tol, tol1, tol2);
           end
           TimeLb2cutScambio = TimeLb1cutScambio + toc
       else
           LowTwoOptS        = lowbOptIneqS;
           TimeLb2cutScambio = TimeLb1cutScambio
       end
       lb2cutScambio = LowTwoOptS + costS;
   end
   %%%%%%%%%%% Cut bounds with the OTHER constraint dualized --- END
  end

   %%%%%%%%%%% Computation and printing of the various bounds --- BEGIN


if (CompSOCRLT)
    tic
    vSoc  = socrlt_bound(Q, c, H, h, {zbar})
    TimeSOCRLT=toc
    Kmax=2*n+40;
    % tic
    % vSoc1= socrlt_pre(Q, c, H, h, {zbar}, Kmax) 
    % TimeSOCRLT1=toc
end
if (CompLift)
    tic
    vLift = lifting_bound(Q, c, a, b);
    TimeLifting=toc
end

if (CompSEP)
    tol=0.00000001;
    maxit=30;
    lazy=true;
    tic
    vSep=sep_bound(Q, c, a, b, lazy, tol, maxit);
    %vSep=sep_bound(Q, c, a, b);
    TimeSEP=toc
    %vSep1= sep_pre(Q, c, a, b, maxit, tol)
end

if (n>2)
    if (Comp1Cut)
        fprintf('  Shor            = %.9f    \n', lowbDual);
        
        fprintf('  lb1cut          = %.9f    \n', lowbOptIneq);
    end
    if (Comp2Cut)
        if ((pstar-lowbOptIneq)>0.0001*abs(pstar))
           fprintf('  lb2cut          = %.9f    \n', LowTwoOpt);
        end
    end
    if (CompScambio)
        fprintf('  --- other constraint dualized (cuts tangent to the ball) ---\n');
        fprintf('  Shor   swapped  = %.9f    \n', ShorScambio);
        fprintf('  lb1cut swapped  = %.9f    \n', lb1cutScambio);
        fprintf('  lb2cut swapped  = %.9f    \n', lb2cutScambio);
        if (Comp2Cut && (pstar-lowbOptIneq)>0.0001*abs(pstar))
            fprintf('  rel gap lb2cut : direct %.3e   swapped %.3e\n', ...
                    (pstar-LowTwoOpt)/abs(pstar), (pstar-lb2cutScambio)/abs(pstar));
        end
    end
end
if (CompLift)
fprintf('  lifting (beta) = %.9f    \n', vLift);
end
if (CompSEP)
    fprintf('  SEP            = %.9f    \n', vSep);
end
if (CompSOCRLT)
    fprintf('  SOC-RLT        = %.9f    \n\n', vSoc);
end
%%%%%%%%%%% Computation and printing of the various bounds --- END


% CROSS-CHECK: no bound can exceed p*. If one does, p* is wrong (the
% multistart has not converged), not the bound.
if (CompLift)
maxBound = max([vLift]);
if maxBound > pstar + 1e-7
    warning(['p* (%.9f) is below a bound (%.9f): the multistart has not ' ...
             'converged. Increase nStart before interpreting the gaps.'], pstar, maxBound);
else
    fprintf('     cross-check: max(bound) - p* = %+.2e  (ok)\n', maxBound - pstar);
end
end
% the same check on the bounds computed with the other constraint dualized:
% they are lower bounds on p* just as the others are, and in Case B the
% dualized constraint is inactive at the optimum, a configuration on which
if (n>2) && CompScambio && (lb2cutScambio > pstar + 1e-7)
    warning(['the two-cut bound with the other constraint dualized (%.9f) exceeds ' ...
             'p* (%.9f): check the multistart or the transformation.'], ...
            lb2cutScambio, pstar);
end
if (n>2)
    if (lowbOptIneq < pstar-0.0001*abs(pstar))
            notExact=notExact+1;
    end
    
    %%%%%%%%%%%% Verification of k* BEGIN
    tic
    fprintf('\n  --- k* with the ellipsoid dualized (orientation of the paper) ---\n');
    kinf=condizioni(Q, c, H, h, xstar, pstar);
    TimeCondizioni=toc
    

if kinf
    fprintf('   k1*         = INFINITE   (no lambda satisfies (C0)-(C2))\n');
    fprintf('   --> in this orientation no finite number of cuts closes the gap.\n');
else
    fprintf('   k1*         = finite\n');
end

    % ---- same test through the procedure of Theorem 14 (no grid) ----------
    tic
    [kinf1, infoC1] = condizioni1(Q, c, H, h, xstar, pstar);
    TimeCondizioni1 = toc
    fprintf('   condizioni1: branch %s; %d evaluations of (C2); lambda_min = %.6f\n', ...
            infoC1.ramo, infoC1.nC2, infoC1.lamMin);
    fprintf('   k1* from condizioni1 = %s    times: %.4f s against %.4f s  (%.1fx)\n', ...
            ternary(kinf1,'INFINITE','finite'), TimeCondizioni1, TimeCondizioni, ...
            TimeCondizioni/max(TimeCondizioni1,eps));
    if kinf1 ~= kinf
        warning(['condizioni and condizioni1 disagree on k*: %s against %s. ' ...
                 'Check the branch "%s".'], ternary(kinf,'INFINITE','finite'), ...
                ternary(kinf1,'INFINITE','finite'), infoC1.ramo);
        fprintf('   margin at lambda_min: %.6e   lambda_c = %.9f\n', ...
                infoC1.margine, infoC1.lamC);
        save(sprintf('discordanza_%d.mat', iter), 'Q','c','H','h','xstar','pstar');
    end
    if kinf1 && ~isempty(infoC1.testimone)
        fprintf('   certificate: lambda_min = %.9f, witness w with L(w,lambda_min) - p* = %+.3e\n', ...
                infoC1.lamMin, infoC1.margine);
    elseif ~kinf1 && isfinite(infoC1.lamCert)
        fprintf('   certificate: lambda = %.9f interior to (lambda_min, min(mu1,lambda_c))\n', ...
                infoC1.lamCert);
    end

    % ---- same test with the OTHER constraint dualized ---------------------
    % k* is not invariant under the exchange of the two constraints: the cuts
    % are tangent to the DUALIZED body, so changing it changes the problem.
    % Here the test is redone on the transformed instance and yields k2*.
    if (CompScambio)
        tic
        us = Hrad*(xstar - h);                  % x* in the exchanged coordinates
        fprintf('\n  --- k* with the ball dualized (swapped orientation) ---\n');
        kinf2 = condizioni(Qs, cs, Hs, hs, us, pstar - costS);
        TimeCondizioni2 = toc
        if kinf2
            fprintf('   k2*         = INFINITE\n');
        else
            fprintf('   k2*         = finite\n');
        end

        tic
        [kinf2a, infoC2] = condizioni1(Qs, cs, Hs, hs, us, pstar - costS);
        TimeCondizioni2a = toc
        fprintf('   k2* from condizioni1 = %s    times: %.4f s against %.4f s  (%.1fx)\n', ...
                ternary(kinf2a,'INFINITE','finite'), TimeCondizioni2a, TimeCondizioni2, ...
                TimeCondizioni2/max(TimeCondizioni2a,eps));
        if kinf2a ~= kinf2
            warning('condizioni and condizioni1 disagree on k2*.');
        end
    end

    %%%%%%%%%%%% Verification of k* END
    
    % ---- difficulty indicator ----------------------------------------------
    
    %%%%%%%%%% Section with the various indicators, little used
    
   % [Theta, inf0] = indicatore(Q, c, H, h, xstar, pstar, lowbDual, Xloc);
    end
fprintf('\n  ---- diagnosis of the instance ----------------------------------\n');
fprintf('   p*          = %+.9f\n', pstar);

if (n>2)
gap2    = (pstar - LowTwoOpt)/max(abs(pstar), 1e-12);     % inexactness of lb2cut
if (CompLift)
    gapLift = (pstar - vLift)   /max(abs(pstar), 1e-12);      % inexactness of the lifted bound
end
if (CompLift)
if (kinf)
    numInf=numInf+1;
  %  gapInf=gapInf+((vLift-LowTwoOpt)/abs(vLift));
    gapInf(numInf)=((vLift-LowTwoOpt)/abs(vLift));
    gapInfAverage=sum(gapInf(1:numInf))/numInf;
else
    numFin=numFin+1;
   % gapFin=gapFin+((vLift-LowTwoOpt)/abs(vLift));
     gapFin(numFin)=((vLift-LowTwoOpt)/abs(vLift));
    gapFinAverage=sum(gapFin(1:numFin))/numFin;
end
end
end
if (evaluated)
    % ---- row of the table returned to the caller ------------------------
    R(end+1) = struct('n',n,'mode',modo,'pstar',pstar, ...
        'shor',lowbDual,'lb1cut',lowbOptIneq,'lb2cut',LowTwoOpt, ...
        'lifting',vLift,'kinf',kinf,'kinf1',kinf1, ...
        'ramo',infoC1.ramo,'caso',casoIst, ...
        'tMultistart',TimeMultistart,'tDual',TimeLbDual, ...
        'tLb1cut',TimeLb1cut,'tLb2cut',TimeLb2cut,'tLifting',TimeLifting, ...
        'tCondizioni',TimeCondizioni,'tCondizioni1',TimeCondizioni1, ...
        'Q',Q,'c',c,'H',H,'h',h,'xstar',xstar); %#ok<AGROW>
    iter=iter+1
    if(n>2)   %%%% Counts of the instances with finite and infinite k*
        notExact
        numInf
        numFin
        gapInfAverage
        gapFinAverage
    end
end
if (CompLift)
if ((pstar-vLift)>(0.0001*abs(pstar)))  %%%% If the lifted bound is not exact, instance data are collected
    Q 
    c 
    H 
    h
    vLift
    pstar
    gapLift=(pstar-vLift)/abs(pstar)
end
end
if ~isempty(nomeLog), diary off; diary on; end   % flush to file
end

% =========================================================================
% CORRELATION STUDY between difficulty and inexactness of lb2cut
% =========================================================================
% correlazione(DAT);

if ~isempty(opts.save)
    save(opts.save, 'R', 'opts');
    fprintf('\n  per-instance table saved in %s\n', opts.save);
end
if ~isempty(nomeLog)
    fprintf('\n==== end of run; output logged in %s ====\n', nomeLog);
    diary off;
end
end
