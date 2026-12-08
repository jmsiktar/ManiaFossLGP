%Optimization script for the lavrentiev phenomenom
warning('off', 'MATLAB:scatteredInterpolant:MeshgridWrn');
warning('off','MATLAB:integral2:MeshgridQuery');  % suppress the warning
%%%%%%%%%%%%%%%%%%%%%% Parameters


%Mesh size
%for i = 1 %can tune this (JMS)
%i = 1;
%N = 2*2^i+1;

N = 25; %testing different values of N not of the form 2*2^i + 1 (JMS)

%beta
beta = 1/20;
%beta = 0.456905396072351;

%%%%%%%%%%%%%%%%%%%%%%

%%Create (Triangular) Mesh
%p: point matrix, e edge matrix, ee edge data, t triangle_matrix
[p,e,ee,t] = createMesh(0,1,3/2,5/2,N); %creates mesh on (0, 1)x(3/2, 5/2)
% %Get affine mappings
aa = getAffineCell(p, t);
%Get affine values
[X,Y,D] = getAffineValues(p, t);
%Get basis parameters
[basisM,basisy] = getLocalBasisParameters( t );

sol = p(1,:).^( (p(2,:) - 1)./p(2,:) ); %reads x^{y - 1/y}

%Initial value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'zeros';
%x0 = zeros(1,N*N);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'sol';
%x0 = sol;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
funname = 'x';
x0 = p(1,:); %reads u_0(x, y) = x
p1 = (p(1,:) == 0); %enforces "left" boundary condition
p2 = (p(1,:) == 1); %enforces "right" boundary condition
bc = (p(1,:) == 0) | (p(1,:) == 1); %enforces both boundary conditions
x0(bc) = [];

%Create options
% if 1
%     options = optimoptions(@fminunc,'Display','iter-detailed','MaxFunEvals',10000000,'TolX',1e-8,'TolFun',1e-8,'MaxIter',10000,'OutputFcn',outf,'UseParallel',true);
% else
%     options = optimoptions(@fminunc,'Display','iter-detailed','MaxFunEvals',10000000,'TolX',1e-6,'TolFun',1e-6,'MaxIter',10000,'UseParallel',true);
% end

%I do not think we need the if-else above for our purposes so just forcing us to use
%this optimoptions (JMS) (revert back if we want figures resembling Figure
%4.5 in feng2016enhanced paper)
delete(gcp('nocreate')); %shuts down parallel pool
parpool('local',8); %dictates # workers (my mac has 8)

%in code
options = optimoptions(@fminunc,'Display','iter-detailed','MaxFunEvals',10000000,'TolX',1e-6,'TolFun',1e-6,'MaxIter',10000,'UseParallel',true);
format long; %more digits of precision displayed

%Setup and run optimization as appropriate
cutoff = true; %if cutoff = false, use Foss functional with no cutoff; if true apply the cutoff of grade beta
if cutoff
   %As per described in Section 4.2 of Schnake+Feng 2016, we first minimize
   %the regular Foss functional and then use that as an initial condition
   %in trying to minimize the functional with the cutoff
   disp('Starting minimization of non-cutoff functional');
   opttrue = @(x) optfuntrue(x,p,t,aa,N,X,Y,D);
   [v, ~, ~, ~, ~] = fminunc(opttrue,x0,options);

   %now we use our solution as an initial condition in cutoff functional
   disp('Now using solution as initial condition to minimize cutoff functional');
   optcutoff = @(x) optfunfast(x,p,t,aa,N,beta,X,Y,D,basisM,basisy,p1,p2,bc);
   [u, fval, exitflag, output, grad] = fminunc(optcutoff, v ,options);
   %display minimum value
   disp('Minimum value of Foss functional with cutoff');
   disp(fval);


else %if N = h + 1 then this option replicates the first row of Table 4.3 in Stefan's thesis, 
    % which is the minimum of the standard FE method. It appears those
    % values converge but not to 0 (hence a Lavrentiev Gap)
   opttrue = @(x) optfuntrue(x,p,t,aa,N,X,Y,D);
   [x, fval, exitflag, output, grad] = fminunc(opttrue,x0,options);
   disp('Minimum value of Foss functional without cutoff');
   disp(fval); 
end
%if we are in cutoff mode we compute the L^2 error of the true Foss
%minimizer and the discrete minimizer with the cutoff
if cutoff
   act = @(x, y) x.^((y - 1)./y); %actual minimizer for Foss functional

   buffer = 1e-8; %add a small buffer since W^{1, 1} norm of actual function can produce a singularity
   xdir = linspace(buffer, 1, N - 2);  % columns: x direction N entries
   ydir = linspace(1.5, 2.5, N);  % rows: y direction N entries
   u = reshape(u, [length(xdir), length(ydir)]);  %the u is just a single vector so we make it 2D to match the original grid...the optimization routine flattened the solution vector into something 1D, annoyingly


    %ndgrid spits out the x and y coordinates of each 2D point in the grid
    Ugrid = reshape(u, [length(xdir), length(ydir)]);
   [Xgrid,Ygrid] = ndgrid(xdir, ydir); 
    F = griddedInterpolant(Xgrid, Ygrid, Ugrid, 'linear', 'nearest');
    udisc = @(xq, yq) F(xq, yq);     
    L2_summand = (Ugrid - act(Xgrid, Ygrid)).^2;
    dx = xdir(2) - xdir(1); dy = ydir(2) - ydir(1);

    %analytic L^2 error formula
    L2_error = sqrt(sum(L2_summand(:)) * dx * dy);

   %finally, display L2 error
   disp('L2 error');
   disp(L2_error);

   %Now we work towards finding the W^{1, 1} error. First, we need the L^1
   %error. The analytic L^1 error formula is:
   L1_summand = abs(Ugrid - act(Xgrid, Ygrid));
   L1_error = sum(L1_summand(:)) * dx * dy;
   disp('L1 error')
   disp(L1_error);

   %NOTE: in general we expect ||E||_{L^1} >= ||E||_{L^2} due to the
   %monotonicity inequality for L^p norms (Follows from Holder inequality)
   %and the fact that the area of the domain being 1

   %Now we need analytic formulas for partial derivatives of actual solution
   %since the partial derivative in y has a singularity, we instill a
   %buffer to prevent blowup when acty is used in derivative calculations
   actx = @(x, y) (y - 1)./y .* x.^(-1./y);
   acty =  @(x, y) act(x,y) .* log(x) ./ (y.^2);

   %Now we define needed difference quotients to obtain a W^{1, 1} seminorm

   Ugridvals = udisc(Xgrid, Ygrid); %evaluates udisc at mesh points

   %now we compute the gradients; the transposes are simply to make sure
   %all gradient vectors go in the appropriate directions to be compatible
   %with each other when using gradient and computing the seminorm
   Ugridvals = Ugridvals'; 
   [U_x, U_y] = gradient(Ugridvals, xdir, ydir); 
   U_x = U_x';
   U_y = U_y';
   Uex_x = ((Ygrid - 1) ./ Ygrid) .* Xgrid.^((Ygrid - 1)./Ygrid - 1);
   Uex_y = - (log(Xgrid) ./ (Ygrid.^2)) .* Xgrid.^((Ygrid - 1)./Ygrid);

   %defines the derivatives of act at the grid points
   actx_h = actx(Xgrid, Ygrid);
   acty_h = acty(Xgrid, Ygrid);

   %computes difference contribution at each grid point
   grad_error_x = abs(Uex_x - actx_h);
   grad_error_y = abs(Uex_y - acty_h);

   %compute differentials
   dx = xdir(2) - xdir(1);
   dy = ydir(2) - ydir(1);

   %summand for W^{1, 1} seminorm
   %NOTE: the role of the (:) is to vectorize. Since the errors are written
   %in a 2D matrix form, sum says we don't care how many dimensions there
   %are, just sum over all the entries
   W11_seminorm_error = sum(grad_error_x(:) + grad_error_y(:)) * dx * dy;

   W11_error = L1_error + W11_seminorm_error;
   disp('W1-1 error');
   disp(W11_error);
end

%JMS: goal now is to find F^{\be}_h(I_h u) where u is the analytic solution
interpolate_cutoff = true;
if interpolate_cutoff %we can opt out of this calculation depending on what tests we want to run
 x = linspace(0, 1, N);
 y = linspace(1.5, 2.5, N);
 [xg, yg] = meshgrid(x, y);
 ug = xg.^((yg - 1)./yg); %solution vector

%flatten
 xf = xg(:);
 yf = yg(:);
 uf = ug(:);
 tri = delaunay(xg, yg); %forms Delaunay triangulation

%the 'nearest' option means that points outside the integration domain return
%interpolant values for the point nearest to it that is inside the
%integration domain
 F = scatteredInterpolant(xf,yf,uf,'linear','nearest');
 u = @(xq, yq) F(xq, yq);

 [Ux, Uy] = gradient(ug, x, y); %compute gradient of U via difference quotients in the coordinate directions
 Uxf = Ux(:); %flatten
 Fx = scatteredInterpolant(xf, yf, Uxf, 'linear', 'nearest');
 du_dx = @(xq, yq) Fx(xq, yq);

%define function handle for what we want to integrate
%NOTE: .^ refers to elementwise powers, while ^. refers to taking a matrix
%exponent
 h = 1/(N - 1);
 cutoff = @(xq, yq) min(h.^(-14.*beta), du_dx(xq, yq).^14).*(yq./(yq - 1)).^14 .* u(xq, yq).^((14-3*yq)./(yq - 1)).*(u(xq, yq).^(yq./(yq - 1))-xq).^2; 
 cutoffValue = 66.*(13./14).^14 * integral2(cutoff, 0, 1, 1.5, 2.5);
 disp('Value of cutoff functional at nodal interpolant of true analytic minimizer for Foss functional');
 disp(cutoffValue);
end 

delete(gcp('nocreate')); %shuts down parallel pool
%end


