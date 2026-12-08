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
%funname = 'x';
%x0 = p(1,:);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'sin(2*pi*x)';
%x0 = sin(2*pi*p(1,:));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'solns/pseudo/pseudo';
%loadname = [funname,num2str(N)];
%load(loadname);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%funname = 'solns/start/start';
%loadname = [funname,num2str(N)];
%load(loadname);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
funname = 'solns/true/soln';
loadname = [funname,num2str(N)];
load(loadname);
x0 = x2;
%x0(3) = -x0(3);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

bc = (p(1,:) == 0) | (p(1,:) == 1);
x0(bc) = [];

x = x0;

fval = opt(x0);
ftrue = opttrue(x0);

% % %Create Textbox
% % textdata={strcat('u0: ',funname),...
% %     strcat('fx: ',num2str(fval)),...
% %     strcat('alpha: 1/',num2str(1/alpha)),...
% %     strcat('exitflag: ',num2str(exitflag)),...
% %     strcat('iter: ',num2str(output.iterations))};
% % textplacementfun = [0.8 0.75 0.2 0.25];


pX = reshape(p(1,:),N,N);
pY = reshape(p(2,:),N,N);

%Add boundary data
x2 = addBoundaryData(x,N);

%Print needed data
fprintf('N = %d: J_h^{alpha}(u_h) = %e, J_h(u_h) = %e, ||u-u_h||_{\\infty} = %e\n',N,fval,ftrue,max(abs(sol-x2)));

fig1 = figure(1);
%plotfunc(p,t,x2);
mesh(pX,pY,reshape(x2,N,N))
title(strcat('Foss 2D Problem: h=1/',num2str(N-1),', alpha = ',num2str(alpha)));
%title(strcat('Foss 2D Problem: h=1/',num2str(N-1),', Standard FEM'));
%annotation('textbox',textplacementfun,'String',textdata);

%Save plot
if 0
    cd testpics
    datedir = strcat(num2str(datenum(date,'dd-mm-yyyy')),'--',date);
    try 
        cd(datedir)
    catch ME
        mkdir(datedir)
        cd(datedir)
    end
    %print(fig1, strcat('DG--n=',num2str(n),'--pen=100--function--unif'),'-dpdf')
    %print(fig2, strcat('DG--n=',num2str(n),'--pen=100--derivative--unif'),'-dpdf')
    print(fig1, strcat('cutoff2d','--N=',num2str(N),'--alpha=',num2str(1/alpha),'.eps'),'-depsc')
    cd ..
    cd ..
end
