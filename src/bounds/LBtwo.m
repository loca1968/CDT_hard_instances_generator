function [lowb,xstar,xstardue,optind,reduceeta,lambda1,valcurr,valcurr1,valcurr2,valcurr3] = LBtwo(n,v,v1,Q,A,q,a,a0,lambdamin1,lambdamax1)
  reduceeta=0;
  optind=0;
  xstar=zeros(n,1);
  xstardue=zeros(n,1);
tol=0.0001;
tol1=0.000001;
tol2=0.0001;
tol3=0.000000000001;
lambdamin=lambdamin1; 
  lambdamax=lambdamax1;
  auxv=(2*(A*v)'+a);  
  NullV=null(auxv);
  auxv1=(2*(A*v1)'+a);
  NullV1=null(auxv1);
%   v
%   v1
%   
   lowb=-1000000;
          
          if (lambdamax-lambdamin<tol)
              lambdamax=lambdamax+(2*tol/3);
              lambdamin=lambdamin-(2*tol/3);
          end
  while (lambdamax-lambdamin>tol)
    lambda=(lambdamax+lambdamin)/2;
    
    
    %%% local nonglobal trust region %%%  
    
    fun=@(mu)norma(mu,Q,A,lambda,q,a,n);
    e=sort(eig(Q+lambda*A));
    
    
    
    
    
      if (e(1)>=0)
          bb=(Q+lambda*A)\(-0.5*(q+lambda*a)');
      end
      if (e(1)>=0 && norm(bb)<=1)
          xcurr=bb;
        if (auxv1*(xcurr-v1)<=tol1  && auxv*(xcurr-v)<=tol1)
             valcurr=bb'*(Q+lambda*A)*bb+(q+lambda*a)*bb-lambda*a0;
        else
            valcurr=1000000;
        end
 
            
      else
          valcurr=100000;
      end
    
    
    
    
    if (valcurr>1000)
    
   zdef=0;     
   if (fun(-e(1)+tol3)>0 && fun(-e(1)+10000)<0)
              mu2=fzero(fun,[(-e(1)+tol3) -e(1)+10000]);    
              zstar=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
              zdef=1;
   else
       aaa=1;
       
    end
    choosemin=0;
    if (zdef==1 && auxv1*(zstar-v1)<=0  && auxv*(zstar-v)<=0) 
        choosemin=1;
    end
    mu0=-(e(1)+e(2))/2;
    mu1=fminbnd(fun,-e(2),-e(1));
    if (fun(mu1)>0)
        valcurr=1000000000000;
    else
      mu2=fzero(fun,[mu1 (-e(1)-tol3)]);
      xcurr=(Q+lambda*A+mu2*eye(n))\(-0.5*(q'+lambda*a'));
      valcurr=xcurr'*(Q+lambda*A)*xcurr+(q+lambda*a)*xcurr-lambda*a0;
      if (auxv*(xcurr-v)>tol1 || auxv1*(xcurr-v1)>tol1)
          valcurr=1000000;
      end
    end
    end
    %%% local nonglobal trust region - fine %%%
    
    %%% local nonglobal first linear active  %%% 
      
      Q1=NullV'*(Q+lambda*A)*NullV;
      q1=2*v'*(Q+lambda*A)*NullV+(q+lambda*a)*NullV;
      B1=NullV'*NullV;
      b1=2*v'*NullV;
      b0=1-v'*v;
      e1=sort(eig(Q1));
      fun2=@(mu) norma1(mu,Q1,q1,B1,b1,b0);
      
     %%%% NEW BEGIN%%%
     
     
     
     
      if (e1(1)>=0)
          bb=Q1\(-0.5*(q1)');
      end
      if (e1(1)>=0 && norm(bb)<=1)
          xaux=v+NullV*bb;
        if (auxv1*(xaux-v1)<=tol1)
             valcurr1=bb'*Q1*bb+q1*bb+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
        else
            valcurr1=1000000;
        end
 
            
      else
          valcurr1=100000;
      end
     
     
     
     
     if (valcurr1>1000)
      if (fun2(-e1(1)+10000)>0)
          valcurr1=10000000;
      else
          if (fun2(-e1(1)+100)<0)
              mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+100]);
          elseif(fun2(-e1(1)+1000)<0)
            mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+1000]);
          else
             mu3=fzero(fun2,[(-e1(1)+tol3) -e1(1)+10000]);
          end
      
      bb=(Q1+mu3*B1)\(-0.5*(q1'+mu3*b1'));
      xaux=v+NullV*bb;
      if ((2*(A*v1)'+a)*(xaux-v1)<=tol1)
             valcurr1=bb'*Q1*bb+q1*bb+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
       %%% global second linear active and feasible - fine  %%%
      else
          valcurr1=10000000;
      end
      end
     end
      %%%NEW END%%%
          %%% local nonglobal second linear active and feasible  %%%
      
      
      if (valcurr1>1000)
         
          
          if (n>2)
           mu0=-(e1(1)+e1(2))/2;
           mu1=fminbnd(fun2,-e1(2),-e1(1));
          else
              mu1=fminbnd(fun2,-100000000,-e1(1));
          end
          
          
          
       % mu1=fminbnd(fun2,-e1(2),-e1(1));  
        
      if (fun2(mu1)>0)
        valcurr1=100000000000000;
      else
         mu3=fzero(fun2,[mu1 (-e1(1)-tol3)]); 
         b=(Q1+mu3*B1)\(-0.5*(q1'+mu3*b1'));
         valcurr1=b'*Q1*b+q1*b+v'*(Q+lambda*A)*v+(q+lambda*a)*v-lambda*a0;
         xaux=v+NullV*b;
         if (auxv1*(xaux-v1)>tol1)
          valcurr1=1000000;
         end
      end
      end 
         
    
      %%% local nonglobal first linear active - fine  %%% 
      
    
      
      Q2=NullV1'*(Q+lambda*A)*NullV1;
      q2=2*v1'*(Q+lambda*A)*NullV1+(q+lambda*a)*NullV1;
      B2=NullV1'*NullV1;
      b12=2*v1'*NullV1;
      b02=1-v1'*v1;
      e2=sort(eig(Q2));
      if (e2(1)>=0)
          hh=Q2\(-0.5*(q2)');
      else
          valcurr2=100000;
      end
      if (e2(1)>=0 && norm(hh)<=1)
        xstar1=v1+NullV1*hh;
        if (auxv*(xstar1-v)<=tol1)
             valcurr2=hh'*Q2*hh+q2*hh+v1'*(Q+lambda*A)*v1+(q+lambda*a)*v1-lambda*a0;
        else
            valcurr2=100000;
        end
      else
          valcurr2=10000;
      end 
       %%% global second linear active and feasible %%%
       
      if(valcurr2>1000)
      fun4=@(mu) norma1(mu,Q2,q2,B2,b12,b02);
      if (fun4(-e2(1)+10000)>0)
          valcurr2=10000000;
      else
          if (fun4(-e2(1)+100)<0)
              mu3=fzero(fun4,[(-e2(1)+tol3) -e2(1)+100]);
          elseif(fun4(-e2(1)+1000)<0)
            mu3=fzero(fun4,[(-e2(1)+tol3) -e2(1)+1000]);
          else
             mu3=fzero(fun4,[(-e2(1)+tol3) -e2(1)+10000]);
          end
      
      
        bb=(Q2+mu3*B2)\(-0.5*(q2'+mu3*b12'));
      % end
%       end
%       if (fun4(-e2(1)+10000)>0)
%           valcurr2=10000000;
%       else
         xstar1=v1+NullV1*bb;
      if (auxv*(xstar1-v)<=tol)
             valcurr2=bb'*Q2*bb+q2*bb+v1'*(Q+lambda*A)*v1+(q+lambda*a)*v1-lambda*a0;
       %%% global second linear active and feasible - fine  %%%
      else
          valcurr2=100000;
      end
      end
      end
          %%% local nonglobal second linear active and feasible  %%%
      if (valcurr2>1000)    
      if (n>2)
      mu0=-(e2(1)+e2(2))/2;
      mu1=fminbnd(fun4,-e2(2),-e2(1));
          else
              mu1=fminbnd(fun4,-100000000,-e2(1));
          end
      if (fun4(mu1)>0)
        valcurr2=100000000000000;
      else
         mu3=fzero(fun4,[mu1 (-e2(1)-tol*0.0000001)]);
%          H2=inv(Q2+mu3*B2);
%          bb=-0.5*H2*(q2'+mu3*b12');
         bb=(Q2+mu3*B2)\(-0.5*(q2'+mu3*b12'));
         xstar1=v1+NullV1*bb;
         if (auxv*(xstar1-v)<=tol1)
             valcurr2=bb'*Q2*bb+q2*bb+v1'*(Q+lambda*A)*v1+(q+lambda*a)*v1-lambda*a0;
         else
             valcurr2=10000000000;
         end
      end    
      %%% local nonglobal second linear active and feasible  - fine %%%
      end
      %end
      %%% Both active %%%
      
      
auxv2=[(2*(A*v)'+a); (2*(A*v1)'+a)];
h1=[(2*(A*v)'+a)*v; (2*(A*v1)'+a)*v1];
NullV2=null(auxv2);
v2=auxv2\h1;

if(n==2)
    if (v2'*v2<=1)
        valcurr3=v2'*(Q+lambda*A)*v2+(q+lambda*a)*v2;
        xstar3=v2;
    else
        valcurr3=1000000000000;
    end
else
      
Q3=NullV2'*(Q+lambda*A)*NullV2;
      q3=2*v2'*(Q+lambda*A)*NullV2+(q+lambda*a)*NullV2;
      B3=NullV2'*NullV2;
      b13=2*v2'*NullV2;
      b03=1-v2'*v2;
      e3=sort(eig(Q3));
      
      
      if (e3(1)>=0)
          hh=Q3\(-0.5*(q3)');
      else
          valcurr3=100000;
      end
      if (e3(1)>=0 && norm(hh)<=1)
        xstar3=v2+NullV2*hh;
        valcurr3=xstar3'*(Q+lambda*A)*xstar3+(q+lambda*a)*xstar3-lambda*a0;
      else
          valcurr3=100000;
      end       
      
      
     if(valcurr3>1000)
      fun5=@(mu) norma1(mu,Q3,q3,B3,b13,b03);
      if (fun5(-e3(1)+10000)>0)
          valcurr3=10000000;
      else
          if (fun5(-e3(1)+100)<0)
              mu3=fzero(fun5,[(-e3(1)+tol3) -e3(1)+100]);
          elseif(fun5(-e3(1)+1000)<0)
            mu3=fzero(fun5,[(-e3(1)+tol3) -e3(1)+1000]);
          else
             mu3=fzero(fun5,[(-e3(1)+tol3) -e3(1)+10000]);
          end
%       H3=inv(Q3+mu3*B3);
%       bbb=-0.5*H3*(q3'+mu3*b13');
      bbb=(Q3+mu3*B3)\(-0.5*(q3'+mu3*b13'));
      xstar3=v2+NullV2*bbb;
   
      valcurr3=bbb'*Q3*bbb+q3*bbb+v2'*(Q+lambda*A)*v2+(q+lambda*a)*v2-lambda*a0; 
      end
     end
end

      %%% Both active - fine%%%  
      
%  valcurr
%  valcurr1
%  valcurr2
%  valcurr3
      if (min(valcurr1,min(valcurr2,valcurr3))<valcurr-tol1 || choosemin==1)
          lambdamin=lambda;
%          xstar=v+NullV*b;
          reduceeta=1;
          
         
          
          if (min(valcurr1,min(valcurr2,valcurr3))>lowb)
              lowb=min(valcurr1,min(valcurr2,valcurr3));
              if (valcurr1< valcurr2 && valcurr1<valcurr3)
                  xstar=xaux;
                  optind=1;
              elseif(valcurr2<= valcurr1 && valcurr2<valcurr3)
                  xstar=xstar1;
                  optind=2;
              else
                  xstar=xstar3;
                  if (valcurr2>valcurr1 && valcurr1>valcurr3+0.2)
                      optind=4;
                  elseif (valcurr1>valcurr2 && valcurr2>valcurr3+0.2)
                      optind=3;
                  else
                      
                      if (valcurr2<valcurr1)
                          optind=5;
                          xstardue=xstar1;
                      else
                          optind=6;
                          xstardue=xaux;
                      end
                  end
              end
          end
      else
          %lambdamax=lambda;
          if (xcurr'*A*xcurr+a*xcurr-a0<=0)%tol2)
          lambdamax=lambda;
          z2=xcurr;
          else
              lambdamin=lambda;
          end
          if (valcurr>lowb)
             lowb=valcurr;
             
          end
      end
    
%       lowb
       lambda1=lambdamax;
  end
% z2
% xstar
% v
% v1
end




% BOUNDS_PRECOMPILED  SOC-RLT and SEP (lazy) with a PRECOMPILED YALMIP model.
%
% Idea: optimize recompiles the model at every call, and in a cutting plane
% method this cost is paid at every iteration. With optimizer the model is
% compiled ONCE and the data that change enter as parameters, so that every
% iteration is a pure solve.
%
% The trick is that the STRUCTURE of the constraints must stay fixed: a maximum
% number of constraints is preallocated and the unused ones are made VACUOUS
% instead of being removed. For the Lorentz cones it is enough to zero the
% direction; for the equalities a slack is used whose bound is a parameter.
%
% WARNING: code not executed while being written (Mosek unavailable).
