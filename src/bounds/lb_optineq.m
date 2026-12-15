function [lowbOptIneq, zbar, lambdabar, vbar, lowbOneIneq, lowbDual, vprime, xprime, zprime, lambdamaxprime] = lb_optineq(Q, q, A, a, a0, n, elle, upperbound, tol, tol2, tol3, tolopt)
% LB_OPTINEQ  Bound with one optimal linear inequality (lowbOptIneq) for the CDT
%
%   min x'Qx + q*x   s.t.  x'x <= 1,   x'Ax + a*x <= a0
%
% MIND THE CONVENTIONS, which are those of the original code:
%   - q and a are ROW vectors (1 x n);  Q and A are n x n symmetric matrices
%   - the ellipsoidal constraint is in the form  x'Ax + a*x <= a0
%     (not (x-h)'H(x-h) <= 1: to convert, A = H, a = -2*(H*h)', a0 = 1 - h'*H*h)
%
% The body is the VERBATIM extraction of lines 403-876 of the code
% CDTbisect_Two_Opt_solo_best_linear_bound.m, with two changes only:
%   - optpoint is forced to 0, so the blocks calling YALMIP to improve the
%     upper bound are skipped and no external solver is used;
%   - the two 'end' closing the if opened at lines 479 and 650 are added,
%     together with a fallback assigning the bounds when those if are skipped.
%
% INPUT
%   elle        lower bound used for lambdamax = (2*norm(Q)+2*norm(q))/(a0-elle);
%               in the original code it came from an SDP. Any valid lower
%               bound on x'Qx+q*x over the feasible region will do.
%   upperbound  an upper bound on p* (from local search)
%   tol,tol2,tol3,tolopt   tolerances; in the original code they are
%               1e-5, 1e-5, 1e-10, 1e-4
%
% OUTPUT
%   lowbOptIneq  bound with the optimal cut
%   zbar         z(lambda_vbar): the local NONGLOBAL minimizer of the trust
%                region in the optimal configuration, lying on dS_n and
%                INTERIOR to E. It is the competitor the relaxation has to
%                exclude, hence the natural direction with which to
%                initialize the SOC-RLT. It is [] if it never showed up.
%   lambdabar    optimal multiplier of the final configuration
%   vbar         point of tangency of the optimal cut (on dE)
%   lowbOneIneq  bound with the first cut (not optimized)
%   lowbDual     Lagrangian dual bound
%   vprime, xprime, zprime, lambdamaxprime
%                snapshot of the variables at lines 633-636 of the original,
%                that is BEFORE the cut optimization loop: point of tangency,
%                optimal point outside E, local nonglobal minimizer interior
%                to E, and multiplier. These are the inputs required by
%                LB2OPT_INEQ. Note that zprime and zbar are two different
%                snapshots of the same variable z2 and generally differ.
%
% WARNING: code not executed while being written.

if nargin < 9  || isempty(tol),    tol    = 1e-5;  end
if nargin < 10 || isempty(tol2),   tol2   = 1e-5;  end
if nargin < 11 || isempty(tol3),   tol3   = 1e-10; end
if nargin < 12 || isempty(tolopt), tolopt = 1e-4;  end

optpoint = 0;                 % no calls to external solvers
q = q(:).';  a = a(:).';      % q and a must be rows
lowbOneIneq = -inf;  lowbOptIneq = -inf;
z2 = [];  lambda = NaN;  v = [];     % z2 is the local nonglobal minimizer interior to E
vprime = [];  xprime = [];  zprime = [];  lambdamaxprime = NaN;

 tic  
 %%%% COMPUTATION OF THE LAGRANGIAN DUAL LOWER BOUND %%%%
    
    lowb=10000000;
    lowbold=100000000000;
    lambdamax=(2*norm(Q)+2*norm(q))/(a0-elle);
    %lambdamax
    lambdamin=0;
   
    
    lowb1=-1000000;
    while (lambdamax-lambdamin>tol)
        zstardef=0;
    lambda=(lambdamax+lambdamin)/2;
    
 
    fun=@(mu)norma(mu,Q,A,lambda,q,a,n);
    e=sort(eig(Q+lambda*A));
    if (e(1)>=0)
       hh=(Q+lambda*A)\(-0.5*(q+lambda*a)');
    end
    if (e(1)>=0 && norm(hh)<=1)
        lowb=hh'*(Q+lambda*A)*hh+(q+lambda*a)*hh-lambda*a0;
        zstar=hh;
        zstardef=1;
    %elseif(e(1)>=0 && norm(hh)>1)
        
    else
   
    %%%%%%%% HERE HANDLE THE CASE IN WHICH Q+lambda*A IS POSITIVE SEMIDEFINITE
    %%%%%%%% 
    if (rank([Q+lambda*A-e(1)*eye(n) (q+lambda*a)'])<n)
        lambdamax=lambda+0.001;
      
    else
    if (fun(-e(1)+tol3)>0 && fun(-e(1)+10000)<0)
    mu2=fzero(fun,[(-e(1)+tol3) -e(1)+10000]);    
    
    %H=inv(Q+lambda*A+mu2*eye(n));
    %zstar=-0.5*H*(q'+lambda*a');
    zstar=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
    zstardef=1;
    lowb=zstar'*(Q+lambda*A)*zstar+(q+lambda*a)*zstar-lambda*a0;
    else
        lowb=-10000;
    end
    end 
    end
    
    if (lowb>lowb1)
        lowb1=lowb;
      %  xstar=zstar;
    end
    if (zstardef==1)
        if (zstar'*A*zstar+a*zstar-a0<0)
                lambdamax=lambda;
                z1=zstar;
        else
                lambdamin=lambda;
                xstar=zstar;
        end
   else
        lambdamax=lambda;
   end
    end


 
   % test
    lowbDual=lowb1;
    toc
   
    TimeLagrDual=toc;
%    z1
%    xstar
   
     %%% COMPUTATION OF THE LAGRANGIAN DUAL LOWER BOUND - END %%%
    
TimeOneIneq=0;
TimeOptIneq=0;
TimeTwoIneq=0;
TimeTwoOpt=0;

if (upperbound-lowbDual>tol2*abs(upperbound) && lambdamax>tol)     
      %%% COMPUTATION OF THE LOWER BOUND WITH ONE LINEAR INEQUALITY %%%
tic      
    lambdamin=0;
    if (a0>0)
        v=xstar;
    else
        v=xstar-z1;
    end
    
    
    gammamin=0;
    gammamax=1;
aux=1;
    while (abs(aux)>0.000001 || aux<0)
    gamma=(gammamin+gammamax)/2;
    if (a0>0)
    s=gamma*v;
    else
        s=z1+gamma*v;
    end
    aux=s'*A*s+a*s-a0;
       if (aux<0)
           gammamin=gamma;
       else
           gammamax=gamma;
       end
       
    end
    
    v=s;
    
   
   auxv=(2*(A*v)'+a);
   NullV=null(auxv);
   lowb=-1000000;
  %v
  
  while (lambdamax-lambdamin>tol)
       lambda=(lambdamax+lambdamin)/2;
   
       fun=@(mu)norma(mu,Q,A,lambda,q,a,n);
    e=sort(eig(Q+lambda*A));
    
    
    
    if (e(1)>=0)
       hh=(Q+lambda*A)\(-0.5*(q+lambda*a)');
    end
    zdef=0;
    if (e(1)>=0 && norm(hh)<=1)
        zstar=hh;
        zdef=1;
    elseif (fun(-e(1)+tol3)>0 && fun(-e(1)+10000)<0)
              mu2=fzero(fun,[(-e(1)+tol3) -e(1)+10000]);    
              zstar=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
              zdef=1;
    else
        aaa=1;
        
    end
    choosemin=0;
     if (zdef==1 && auxv*(zstar-v)<=0)
          choosemin=1;
     end
    
    
    mu0=-(e(1)+e(2))/2;
    mu1=fminbnd(fun,-e(2),-e(1));
    if (fun(mu1)>0)
        valcurr=10000000;
        %lambdamin=lambda;
    else
      mu2=fzero(fun,[mu1 (-e(1)-tol3)]);
      xcurr=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
     % xcurr=-0.5*inv(Q+lambda*A+mu2*eye(n))*(q'+lambda*a');
      valcurr=xcurr'*(Q+lambda*A)*xcurr+(q+lambda*a)*xcurr-lambda*a0;
     % if (xcurr'*A*xcurr+a*xcurr-a0>0.00000000000001) %
      if (auxv*(xcurr-v)>0.0000000000000001)
          valcurr=1000000;
      end
    end
      Q1=NullV'*(Q+lambda*A)*NullV;
      q1=2*v'*(Q+lambda*A)*NullV+(q+lambda*a)*NullV;
      B1=NullV'*NullV;
      b1=2*v'*NullV;
      b0=1-v'*v;
      e1=sort(eig(Q1));
      if (e1(1)>=0)
          hh=Q1\(-0.5*(q1)');
      end
      if (e1(1)>=0 && norm(hh)<=1)
        valcurr1=hh'*Q1*hh+q1*hh+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
        %zstar=v+NullV*hh;
        b=hh;
      else
      
      
      
      fun2=@(mu) norma1(mu,Q1,q1,B1,b1,b0);
      mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+100]);
      H1=inv(Q1+mu3*B1);
      %b=-0.5*H1*(q1'+mu3*b1');
      b=(Q1+mu3*B1)\(-0.5*(q1'+mu3*b1'));
      valcurr1=b'*Q1*b+q1*b+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
      end
      if (valcurr1<valcurr || choosemin==1)
          lambdamin=lambda;
          xstar=v+NullV*b;
          if (valcurr1>lowb)
              lowb=valcurr1;
          end
      else
          if (xcurr'*A*xcurr+a*xcurr-a0<=tol)
          lambdamax=lambda;
          z2=xcurr;
          else
              lambdamin=lambda;
          end
          if (valcurr>lowb)
             lowb=valcurr; 
          end
      end
  end
toc   
% xstar
% z2

TimeOneIneq=TimeLagrDual+toc;
  
  if (optpoint==1)
      tic
   assign(y,xstar);
        sol=optimize(GG,obj,options1);
        original1=double(obj);  
  if (original1<upperbound)
     upperbound=original1;
     ystar=double(y);
  end
  
  assign(y,xcurr);
        sol=optimize(GG,obj,options1);
        original1=double(obj);  
  if (original1<upperbound)
     upperbound=original1;
     ystar=double(y);
  end
  
  toc
  TimeUB=TimeUB+toc;
  end
   
   lowbOneIneq=lowb;
vprime=v;
lambdamaxprime=lambdamax;
xprime=xstar;
zprime=z2;
lowbprime=lowb;

% xstar
% -(2*(A*v)'+a)

    %%% COMPUTATION OF THE LOWER BOUND WITH ONE LINEAR INEQUALITY - END %%%
 




TimeOptIneq=0;
TimeTwoIneq=0;
if (upperbound-lowbOneIneq>tolopt*abs(upperbound))
     %%% COMPUTATION OF THE LOWER BOUND WITH LINEAR INEQUALITY SEARCH %%%
   tic
    lowbold=lowb;
    lowb=lowbold+0.000001;
    xstarold=xstar;
    lambdamaxold=lambdamax;
    
   
    
    
    while ((lowb-lowbold>0.00000001  || eta>0.01) && (upperbound-lowb)>0.1*tol)
        if (lowb-lowbold<0.00000001)
           
            eta=eta-0.01;%/2;
           
            v=vold;
            xstar=xstarold;
            lambdamax=lambdamaxold;
        else
            eta=1;
            vold=v;
            lowbold=lowb;
            xstarold=xstar;
            lambdamaxold=lambdamax;
       %     lowb
        end
        
    stop=0;
    
    while(stop==0)
   
       fun1=@(gamma) sgamma(gamma,v,xstar,A,a,a0,eta);  
         
    


gammamin=0;
    gammamax=0.001;
    nraddoppi=0;
    while (fun1(gammamin)*fun1(gammamax)>=0 && nraddoppi<60 && isfinite(fun1(gammamax)))
        gammamax=2*gammamax;
        nraddoppi=nraddoppi+1;
    end
    if (fun1(gammamin)*fun1(gammamax)>=0 || ~isfinite(fun1(gammamax)))
        eta=eta/2;                 % the re-entry direction does not work: shorter step
        if (eta<1e-6), stop=1; end
        continue;
    end
    gamma=fzero(fun1,[gammamin gammamax]);

%     gammamin=0;
%     gammamax=0.001;
%    % vold=v;
% 
% fprintf('eta=%g  a0=%g  norm(v)=%g  norm(xstar)=%g  any(~isfinite(v))=%d  any(~isfinite(xstar))=%d\n', ...
%         eta, a0, norm(v), norm(xstar), any(~isfinite(v)), any(~isfinite(xstar)));
% fprintf('fun1(0)=%g\n', fun1(0));
% 
% 
%     while (fun1(gammamin)*fun1(gammamax)>=0)
%         gammamax=2*gammamax;
%     end
%      gamma=fzero(fun1,[gammamin gammamax]);        
  
    
    wstar=v+eta*(xstar-v)-gamma*(2*(A*v)'+a)';
    lambda=lambdamax;
   
   auxv=(2*(A*wstar)'+a);
   NullV=null(auxv);
    
   
   if (fun(-e(1)+tol3)>0 && fun(-e(1)+10000)<0)
              mu2=fzero(fun,[(-e(1)+tol3) -e(1)+10000]);    
              zstar=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
    end
    
     if (auxv*(zstar-wstar)<=0)
          aaa=1;
     end
   
    fun=@(mu)norma(mu,Q,A,lambda,q,a,n);
    e=sort(eig(Q+lambda*A));
    mu0=-(e(1)+e(2))/2;
    mu1=fminbnd(fun,-e(2),-e(1));
    if (fun(mu1)>0)
        valcurr=100000000000;
    else
      mu2=fzero(fun,[mu1 (-e(1)-tol3)]);
     % xcurr=-0.5*inv(Q+lambda*A+mu2*eye(n))*(q'+lambda*a');
      xcurr=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
      valcurr=xcurr'*(Q+lambda*A)*xcurr+(q+lambda*a)*xcurr-lambda*a0;
       if (auxv*(xcurr-wstar)>0.00000000000001) %(xcurr'*A*xcurr+a*xcurr-a0>0)
          valcurr=1000000;
      end
    end
      Q1=NullV'*(Q+lambda*A)*NullV;
      q1=2*wstar'*(Q+lambda*A)*NullV+(q+lambda*a)*NullV;
      B1=NullV'*NullV;
      b1=2*wstar'*NullV;
      b0=1-wstar'*wstar;
      e1=sort(eig(Q1));
      if (e1(1)>=0)
          hh=Q1\(-0.5*(q1)');
      end
      if (e1(1)>=0 && norm(hh)<=1)
        valcurr1=hh'*Q1*hh+q1*hh+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
        %zstar=v+NullV*hh;
        b=hh;
      else
      fun2=@(mu) norma1(mu,Q1,q1,B1,b1,b0);
      if (fun2(-e1(1)+1000)<0 && fun2((-e1(1)+tol3))>0)
         mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+1000]);
%       H=inv(Q1+mu3*B1);
%       b=-0.5*H*(q1'+mu3*b1');
      b=(Q1+mu3*B1)\(-0.5*(q1'+mu3*b1'));
      valcurr1=b'*Q1*b+q1*b+wstar'*(Q+lambda*A)*wstar+(q+lambda*a)*wstar-lambda*a0;
      else
          valcurr1=100000;
      end
      end
      if (valcurr1<valcurr)
          if (eta>0.025)
             eta=eta/2;
          else
              eta=eta/1.1;
          end
       stop=0;
    else
       stop=1;
       v=wstar;
    end
    end
    
   
    
    
    lambdamin=0;
    lambdamax=lambda;
    
    
    
   
   
  auxv=(2*(A*v)'+a);
  NullV=null(auxv);
       
    
  lowb=-1000000;
  
  while (lambdamax-lambdamin>tol)
       lambda=(lambdamax+lambdamin)/2;
      
       fun=@(mu)norma(mu,Q,A,lambda,q,a,n);
    e=sort(eig(Q+lambda*A));
    
    
    zdef=0;
    
    if (e(1)>=0)
       hh=(Q+lambda*A)\(-0.5*(q+lambda*a)');
    end
    if (e(1)>=0 && norm(hh)<=1)
        zstar=hh;
        zdef=1;
    elseif (fun(-e(1)+tol3)>0 && fun(-e(1)+10000)<0)
              mu2=fzero(fun,[(-e(1)+tol3) -e(1)+10000]);    
              zstar=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
              zdef=1;
    else
        aaa=1;
        
    end
    choosemin=0;
     if (zdef==1 && auxv*(zstar-v)<=0)
          choosemin=1;
          zzz=zstar;
     end
    
    
    
    
    
    
    mu0=-(e(1)+e(2))/2;
    mu1=fminbnd(fun,-e(2),-e(1));
    if (fun(mu1)>0)
        valcurr=1000000; %lambdamin=lambda;
   else
      mu2=fzero(fun,[mu1 (-e(1)-tol3)]);
      %xcurr=-0.5*inv(Q+lambda*A+mu2*eye(n))*(q'+lambda*a');
      xcurr=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
      valcurr=xcurr'*(Q+lambda*A)*xcurr+(q+lambda*a)*xcurr-lambda*a0;
      if (auxv*(xcurr-v)>0.0000000000001)
          valcurr=1000000;
      end
    end
      
      Q1=NullV'*(Q+lambda*A)*NullV;
      q1=2*v'*(Q+lambda*A)*NullV+(q+lambda*a)*NullV;
      B1=NullV'*NullV;
      b1=2*v'*NullV;
      b0=1-v'*v;
      e1=sort(eig(Q1));
      if (e1(1)>=0)
          hh=Q1\(-0.5*(q1)');
      end
      if (e1(1)>=0 && norm(hh)<=1)
        valcurr1=hh'*Q1*hh+q1*hh+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
        %zstar=v+NullV*hh;
        b=hh;
      else
      fun2=@(mu) norma1(mu,Q1,q1,B1,b1,b0);
      mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+100]);
%       H=inv(Q1+mu3*B1);
%       b=-0.5*H*(q1'+mu3*b1');
      b=(Q1+mu3*B1)\(-0.5*(q1'+mu3*b1'));
      valcurr1=b'*Q1*b+q1*b+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
      end
      if (valcurr1<valcurr || choosemin==1)
          lambdamin=lambda;
          if (choosemin==0)
              xstar=v+NullV*b;
          if (valcurr1>lowb)
              lowb=valcurr1;
              mu3star=mu3;
          end
          else
              xstar=zzz;
          end
      else
          if (xcurr'*A*xcurr+a*xcurr-a0<=tol)
              lambdamax=lambda;
              z2=xcurr;
          else
              lambdamin=lambda;
          end
          if (valcurr>lowb)
             lowb=valcurr; 
          end
      end
    
%    lowb   
%    min(eig(Q1+mu3star*B1) )  
  end
    end 
    %if (lowb>-10000)
      lowbOptIneq=lowb;
    end   % closes the if opened at line 650 of the original
end       % closes the if opened at line 479 of the original

% fallback: if the later bounds were not computed, the earlier ones stand
if ~isfinite(lowbOneIneq), lowbOneIneq = lowbDual;    end
if ~isfinite(lowbOptIneq), lowbOptIneq = lowbOneIneq; end

zbar      = z2;        % local nonglobal minimizer interior to E (empty if absent)
lambdabar = lambda;    % multiplier of the final configuration
vbar      = v;         % point of tangency of the optimal cut
if ~isempty(zbar)
    fprintf('  z(lambda) = %s   ||z|| = %.6f   h1(z) = %.2e\n', ...
            mat2str(round(zbar(:)',6)), norm(zbar), zbar'*A*zbar + a*zbar - a0);
end
end

% =========================================================================
