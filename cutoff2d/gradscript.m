%Optimization script for the lavrentiev phenomenom

%%%%%%%%%%%%%%%%%%%%%% Parameters


%Mesh size
N = 41;

%alpha
alpha = 1/6;

%%%%%%%%%%%%%%%%%%%%%%

%Create Mesh
[p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
%Get affine mappings
aa = getAffineCell(p,t);
%Get affine values
[X,Y,D] = getAffineValues( p,t,aa );
%Get basis parameters
[basisM,basisy] = getLocalBasisParameters( t );

%Objective function
oldopt = @(x) optfun(x,p,t,aa,N,alpha);
opt = @(x) optfunfast(x,p,t,aa,N,alpha,X,Y,D,basisM,basisy);
opttrue = @(x) optfuntrue(x,p,t,aa,N,X,Y,D);

outf = @(x,y,z) outfun(x,y,z,p,t,N);
%outf = @(x,y,z) optplotx(x,y,z,p,t,N);

sol = p(1,:).^( (p(2,:) - 1)./p(2,:) );

%Initial value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'zeros';
%x0 = zeros(1,N*N);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'sol';
%x0 = sol;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
funname = 'x';
x0 = p(1,:);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'exp(x+y)';
%x0 = exp(p(1,:)+p(2,:));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'sin(2*pi*x)';
%x0 = sin(2*pi*p(1,:));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'pseudo';
%loadname = [funname,num2str(N)];
%load(loadname);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'start';
%loadname = [funname,num2str(N)];
%load(loadname);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'soln';
%loadname = [funname,num2str(N)];
%load(loadname);
%x0 = x2;
%x0(3) = -x0(3);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

bc = (p(1,:) == 0) | (p(1,:) == 1);
x0(bc) = [];
delta = eps^(1/2);
NN = size(x0,2);

hess = zeros(NN);
parfor i=1:NN
    di = zeros(1,NN);
    dj = zeros(1,NN);
    di(i) = delta;
    for j=1:NN
        dj(j) = delta;
        hess(i,j) = (opt(x0+di+dj) - opt(x0+di-dj) - opt(x0-di+dj) + opt(x0-di-dj))/(4*delta*delta);
        dj(j) = 0;
    end
    di(i) = 0;
end
H = hess(:);
I = find(H > 0);
HH = H(I);


