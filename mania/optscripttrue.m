%Looped minimization for standard FEM applied to Mania example
solns = cell(1,10);
mesh = cell(1,10);

%for i=1:5 %spits out values of n = 10, 20, 40, 80, 160
    
    %n = 5*2^i;
    n = 10; %JMS: I commented this in to just run one value of n at a time (instead of the for loop)
    
    %JMS: adjusted tolerances from 1e-11 to 1e-6
    opts = optimoptions(@fminunc,'Algorithm','quasi-newton',...
    'TolFun',1e-6,'MaxFunEvals',1000000,'MaxIter',4000,'TolX',1e-6,...
   'display','iter-detailed','FinDiffType','central');

    %uniform mesh 0, 1/h, 2/h, ..., 1
    p = 0:1/n:1;
    %mesh{i} = p;
    
    x0 = p(2:n);
    
    opt = @(x) optfuntrue(x,p); 
    %opt = @(x) optfunsplit(x, p, 0.25); %JMS added this: this is another
    %way to get the FE minimizer of the cutoff functional, where the last
    %argument is the value of the cutoff parameter alpha
    
    format long;
    [x, fval, exitflag, output, grad] = fminunc(opt, x0, opts);
    
    %tried adding these in to follow optscriptFEMSplit but doesn't seem to
    %match first row of Table 4.2 in dissertation. The reason is that table
    %involves applying the minimizer of the enhanced FEM to the regular
    %Mania functional
    disp('Value of minimizer');
    disp(fval);

    
%end

%soln = p.^(1/3); %true solution to problem

%plot(p,soln,mesh{1},solns{1},'--',mesh{2},solns{2},'--',mesh{3},solns{3},'--',mesh{4},solns{4},'--',mesh{5},solns{5},'--')
%I don't need plots now so I commented this out