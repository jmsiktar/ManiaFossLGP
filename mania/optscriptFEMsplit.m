%FEM with no constaints (put into functional).  Quasi-Newton Search
%CUTOFF METHOD!!!!
%running with alpha and n and spitting out "Value of minimizer" gives
%second row of Table 4.2 in Stefan's dissertation
n = 40; %number of DOFs
deg = 1;
alpha = 2/7;
a = 0; %endpoints
b = 1;
act = @(z) sign(z).*abs(z).^(1/3); %analytical solution
addpath('../')

%meshfunc = @(x) (1/pi)*atan(16*(x-0.5))+(1/2);
%pstart = 1/n:1/n:1-(1/n);
%p = [0,meshfunc(pstart),1];
p = a:(b-a)/n:b;

%ObjectionFunction
opt = @(x) optfunsplit(x,p,alpha);

%Initial Vector
%%%%%%%%%%    u0 = x
%x0 = meshNumericalDerivative(@(x) (1/2)*x.^2,deg,p);
x0 = p(2:n);
%x0 = p(2:n).^(2/3);
%x0 = uh(2:n);
%x0 = .5*randn(size(p(2:n)));
%x0 = p(2:n)-sin(2*pi*p(2:n));

%%%%%%%%%%    u0 = sqrt(x)
%sqrtp = p.^(1/2);
%sqrtinterp = @(z) interp1(p,sqrtp,z);
%x0 = L2proj(@(z) sqrtinterp(z),deg,p);

%%%%%%%%%%    u0 = -.01*abs(x-1/2)+.005
%x0 = L2proj(@(z) -.01*abs(z-1/2)+.005,deg,p);


%x0 = reshape(x0,2*n,deg);
disp('Value of Initial Vector')
disp(opt(x0))


%can tweak tolerances readily
opts = optimoptions(@fminunc,'Algorithm','quasi-newton',...
    'TolFun',1e-6,'MaxFunEvals',10000000,'MaxIter',4000,'TolX',1e-6,...
   'display','iter-detailed','FinDiffType','central');

%x is the solution to the problem at the mesh points
%fval is the value of the objective functional at x
[x,fval,exitflag,output,grad] = fminunc(opt,x0,opts);

xsol = x;
x = [0 x 1]; %appending 0 and 1 indicates that solution has boundary value 0 at left endpoint and 1 at right endpoint
sol = @(z) f(z,x,p); %initializes a fe function (see f.m)

plot(x);

format long; %more precision outputted

%displays the minimum value of the cutoff functional
disp('Value of minimizer');
disp(fval);

%displays and calculates the L^2 error of ||u - u_h|| where u is the known exact minimizer with no cutoff 
disp('L2 Error') 
l2 = integral(@(x) (sol(x)-act(x)).^2,a,b)^(1/2);
disp(l2);

%displays and calculates the L^1 error of ||u - u_h|| where u is the known exact minimizer with no cutoff 
disp('L1 Error') 
l1 = integral(@(x) abs(sol(x)-act(x)),a,b);
disp(l1);

%Calculates L^1 error of ||u' - u_h'||, derivatives of exact and numerical
%minimizers
%solution vector for numerical solution at mesh points
sol_numerical = sol(p);
sol_numerical_deriv = diff(sol_numerical)/(1/n);
%solution vector for actual solution at mesh points
act_numerical = act(p);
act_numerical_deriv = diff(act_numerical)/(1/n);
l1_deriv = 1/n * sum(abs(act_numerical_deriv - sol_numerical_deriv));

w11 = l1 + l1_deriv;
disp('W1-1 error')
disp(w11);

%JMS: goal is to find J^{\al}_h(I_h u) where u is the analytic solution
%u(x) = x^{1/3}
local_slopes = diff(act_numerical) ./ diff(p); %change in "y"/change in "x"
midpoints = 0.5*(p(1:end-1) + p(2:end)); %calculates array of midpoints for uniform mesh on [0, 1]
interp_fun_linear = @(xq) interp1(p, act_numerical, xq, 'linear', 'extrap');
interp_fun_deriv = @(xq) interp1(midpoints, local_slopes, xq, 'nearest', 'extrap');
cutoff = @(xq) min(n.^alpha, interp_fun_deriv(xq)).^6 .* ((interp_fun_linear(xq).^3) - xq ).^2;
I = integral(@(xq)(cutoff(xq)), a, b);
disp('Cutoff functional applied to nodal interpolant of minimizer')
disp(I);

