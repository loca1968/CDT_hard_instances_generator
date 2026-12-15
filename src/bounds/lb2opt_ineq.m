function [LowTwoOpt, LowTwoIneq] = lb2opt_ineq(Q, q, A, a, a0, n, vprime, xprime, zprime, lambdamaxprime, lowbOneIneq, upperbound, tol, tol1, tol2)
% LB2OPT_INEQ  Bound with TWO linear inequalities for the CDT
%
%   min x'Qx + q*x   s.t.  x'x <= 1,   x'Ax + a*x <= a0
%
% MIND THE CONVENTIONS, which are those of the original code:
%   - q and a are ROW vectors (1 x n);  Q and A are n x n symmetric matrices
%   - the ellipsoidal constraint is x'Ax + a*x <= a0
%     (from (x-h)'H(x-h) <= 1 one passes with A = H, a = -2*(H*h)', a0 = 1 - h'*H*h)
%
% The body is the VERBATIM extraction of lines 1061-1390 of
% CDTbisect_Two_Opt_solo_best_linear_bound.m, with three changes only:
%   - solveTwoIneq and optpoint are forced, so the block is executed and the
%     branches calling YALMIP are skipped (there are none in the block anyway);
%   - the two 'end' closing the if left open are added;
%   - LowTwoIneq and LowTwoOpt are initialized to the one-cut value.
%
% INPUT (besides the instance data)
%   vprime, xprime, zprime, lambdamaxprime
%               come from the ONE-cut section: they are respectively the point
%               of tangency, the optimal point outside E, the local nonglobal
%               minimizer interior to E and the multiplier, as assigned at
%               lines 633-636 of the original. LB_OPTINEQ returns them once
%               modified to export them.
%   lowbOneIneq value of the one-cut bound (used as a starting point)
%   upperbound  upper bound on p*
%   tol, tol1, tol2   tolerances; in the original 1e-5, 1e-6, 1e-5
%
% OUTPUT
%   LowTwoOpt   bound with the two optimized cuts
%   LowTwoIneq  bound with the two initial cuts
%
% WARNING: code not executed while being written.

if nargin < 13 || isempty(tol),  tol  = 1e-5;  end
if nargin < 14 || isempty(tol1), tol1 = 1e-6;  end
if nargin < 15 || isempty(tol2), tol2 = 1e-5;  end

q = q(:).';  a = a(:).';          % q and a must be rows
optpoint     = 0;                 % no external solvers
solveTwoIneq = 1;                 % the block must be executed
LowTwoIneq   = lowbOneIneq;       % starting values
LowTwoOpt    = lowbOneIneq;
ystar = [];  xstarb = [];  xstarc = [];  optind1 = 0;  %#ok<NASGU>

if (solveTwoIneq==1)
  
  tic
  
  v=vprime;
  v1=xprime;
  lambdamax=lambdamaxprime;
  
 
 % v1=xstar;
 
  if (a0>0)
        v1=xprime;
    else
        v1=xprime-zprime;
    end
    
    

   
 
 
 
  
  %xprime
  
  auxv=(2*(A*v)'+a);  
  NullV=null(auxv);

    gammamin=0;
    gammamax=1;
aux=1;
    while (abs(aux)>0.000001 || aux<0)
    gamma=(gammamin+gammamax)/2;
    if(a0>0)
        s=gamma*v1;
    else
        s=zprime+gamma*(v1-zprime);
    end
    
    
    
    
    
    
    
    
    aux=s'*A*s+a*s-a0;
       if (aux<0)
           gammamin=gamma;
       else
           gammamax=gamma;
       end
       
    end
    
 v1=s;
 if (optpoint==1)
 if (abs(ystar'*A*ystar+a*ystar-a0)<tol1 && (2*(A*ystar)'+a)*(xprime-ystar)>tol1)
  v1=ystar;
 else
     optpoint=0;
 end
 end
% v
% v1

  lambdamin=0; 

  
  [lowb,xstar,xstardue,optind,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,v,v1,Q,A,q,a,a0,lambdamin,lambdamax);
  
  
  LowTwoIneq=lowb;
  toc
  TimeAdded=toc;


tic  



if ((upperbound-LowTwoIneq)<0.0001*abs(upperbound))
    LowTwoOpt=LowTwoIneq;
else
    %SolvedTwoOpt=SolvedTwoOpt+1;
    lowbold=lowb;
    lowb=lowbold+0.000001;
    xstarold=xstar;
    xstardueold=xstardue;
    lambdamaxold=lambdamax;
    v1old=v1;
    vold=v;

etastart=5;
etamin=0.01; %%% all solved with etastart=1 and etamin=0.001
eta=10*etastart;
etastart1=etastart;
eta1=etastart1;


    while ((lowb-lowbold>0.0000001  || eta>etamin) && (upperbound-lowb)>0.1*tol*abs(upperbound))
        if (lowb-lowbold<0.0000001)
            eta=eta/2;
            eta1=eta1/2;
            lambdamax=lambdamaxold;
            if (optind==5 || optind==6)
                v1=v1old;
                v=vold;
            elseif (optind==2 || optind==4)
                v1=v1old;
            else
                v=vold;
            end
            xstar=xstarold;
            xstardue=xstardueold;
        else
            eta=10*etastart;%2*eta;
            eta1=etastart1;
            if (optind==5 || optind==6)
                v1old=v1;
                vold=v;
            elseif (optind==2 || optind==4)
               v1old=v1;
            else
               vold=v;
            end
            lowbold=lowb;
            lambdamaxold=lambdamax;
            xstarold=xstar;
            xstardueold=xstardue;
        end
        
    stop=0;

    while(stop==0 && eta>etamin)
   if(optind==5)
       fun1=@(gamma) sgamma(gamma,v,xstar,A,a,a0,eta);
       fun2=@(gamma) sgamma(gamma,v1,xstardue,A,a,a0,eta1);
   elseif(optind==6)
       fun1=@(gamma) sgamma(gamma,v1,xstar,A,a,a0,eta);
       fun2=@(gamma) sgamma(gamma,v,xstardue,A,a,a0,eta1);
   elseif (optind==2 || optind==4)
       fun1=@(gamma) sgamma(gamma,v1,xstar,A,a,a0,eta);  
   else
       fun1=@(gamma) sgamma(gamma,v,xstar,A,a,a0,eta);  
   end   
        
    gammamin=0;
    gammamax=0.001;
   % vold=v;
  
   
   if (fun1(gammamin)<0.000000000000001 && abs(fun1(gammamin))<tol2)
       gamma=0;
   else
    nradd=0;
    while (fun1(gammamin)*fun1(gammamax)>=0 && gammamax<10 && nradd<60 && isfinite(fun1(gammamax)))
        gammamax=2*gammamax;
        nradd=nradd+1;
    end
    if (gammamax>=10 || ~isfinite(fun1(gammamax)) || fun1(gammamin)*fun1(gammamax)>=0)
        reduceeta=1;          % the re-entry direction does not work: shorter step
        gamma=0;
    else
      gamma=fzero(fun1,[gammamin gammamax]);
    end
   end
   
   
   if (optind==5 || optind==6)
       gammamin=0;
    gammamax=0.001;
      if (fun2(gammamin)<0.000000000000001 && abs(fun2(gammamin))<tol2)
       gamma1=0;
   else
    nradd=0;
    while (fun2(gammamin)*fun2(gammamax)>=0 && gammamax<10 && nradd<60 && isfinite(fun2(gammamax)))
        gammamax=2*gammamax;
        nradd=nradd+1;
    end
    if (gammamax>=10 || ~isfinite(fun2(gammamax)) || fun2(gammamin)*fun2(gammamax)>=0)
        reduceeta=1;
        gamma1=0;
    else
      gamma1=fzero(fun2,[gammamin gammamax]);
    end
   end 
   end
   if (optind==5)
       wstar=v+eta*(xstar-v)-gamma*(2*(A*v)'+a)';
       wstar1=v1+eta1*(xstardue-v1)-gamma1*(2*(A*v1)'+a)';
       if ((2*(A*wstar)'+a)*(xstar-wstar)<=tol1 || (2*(A*wstar1)'+a)*(xstardue-wstar1)<=tol1)
           reduceeta=1;
       else
       [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,wstar,wstar1,Q,A,q,a,a0,lambdamax,lambdamax);
       end
%        if (reduceeta==0)
%        if ((2*(A*wstar1)'+a)*(xstardue-wstar1)<=tol1)
%            reduceeta=1;
%        else
%        [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax]=LBtwo(n,wstar,wstar1,Q,A,q,a,a0,lambdamax,lambdamax);
%        end
%        end
   elseif(optind==6)  
       wstar=v1+eta*(xstar-v1)-gamma*(2*(A*v1)'+a)';
       wstar1=v+eta1*(xstardue-v)-gamma1*(2*(A*v)'+a)';
       if ((2*(A*wstar)'+a)*(xstar-wstar)<=tol1 || (2*(A*wstar1)'+a)*(xstardue-wstar1)<=tol1)
           reduceeta=1;
       else
       [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,wstar1,wstar,Q,A,q,a,a0,lambdamax,lambdamax);
       end
%        if (reduceeta==0)
%        if ((2*(A*wstar1)'+a)*(xstardue-wstar1)<=tol1)
%            reduceeta=1;
%        else
%        [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax]=LBtwo(n,wstar,wstar1,Q,A,q,a,a0,lambdamax,lambdamax);
%        end
%        end
   elseif (optind==2 || optind==4) 
       wstar=v1+eta*(xstar-v1)-gamma*(2*(A*v1)'+a)';
       if ((2*(A*wstar)'+a)*(xstar-wstar)<=tol1)
           reduceeta=1;
       else
       [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,v,wstar,Q,A,q,a,a0,lambdamax,lambdamax);
       end
    else
       wstar=v+eta*(xstar-v)-gamma*(2*(A*v)'+a)';
       if ((2*(A*wstar)'+a)*(xstar-wstar)<=tol1)
           reduceeta=1;
       else
       [lowb,xstarb,xstarc,optind1,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,wstar,v1,Q,A,q,a,a0,lambdamax,lambdamax);
       end
    end
    
%      if (lowb-lowbold<0.0000001)
%             reduceeta=1;
%             lambdamax=lambdamaxold;
%             if (optind==2)
%                 v1=v1old;
%             else
%                 v=vold;
%             end
%             xstar=xstarold;
%      end
    
    
    %end
    
   
    if (reduceeta==1)
       eta=eta/2;
       eta1=eta1/2;
       stop=0;
    else
       stop=1;
       if (optind==5)
           v=wstar;
           v1=wstar1;
       elseif (optind==6)
           v=wstar1;
           v1=wstar;
       elseif (optind==2 || optind==4)
       v1=wstar;
       else
           v=wstar;
       end
    end
    end
    
   
    
    
    lambdamin=0;
    %lambdamax=lambda;
    
%     v
%    v1
    
   [lowb,xstar,xstardue,optind,reduceeta,lambdamax,valcurr,valcurr1,valcurr2,valcurr3]=LBtwo(n,v,v1,Q,A,q,a,a0,lambdamin,lambdamax);
%    lowb
%    v
%    v1
%    
  %lambdamax;

    end
    
%   valcurr
%   valcurr1
%   valcurr2
%   valcurr3

%   if (upperbound-lowb>0.00001*abs(upperbound))    
%       fprintf(fid,'Test = %d, valcurr = %f, valcurr1= %f, valcurr2= %f, valcurr3=%f\n',test, valcurr, valcurr1,valcurr2,valcurr3);
%   end
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
       % if (lowb>LowTwoIneq)
     LowTwoOpt=lowb;
     if (LowTwoOpt<LowTwoIneq)
         LowTwoOpt=LowTwoIneq;
     end
 % end
  end
   end

% the original lines 1377-1393 (timing bookkeeping and the 'else' branch that
% assigned lowbOptIneq) have been removed: they belong to the script and their
% effect is already covered by the fallbacks below.

if ~isfinite(LowTwoIneq), LowTwoIneq = lowbOneIneq; end
if ~isfinite(LowTwoOpt),  LowTwoOpt  = LowTwoIneq;  end
end

% =========================================================================
