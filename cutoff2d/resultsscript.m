%Script to print out results
psvals = zeros(1,10);
tsvals = zeros(1,10);

for i=[1:3]
    
    N = 3*2^i + 1;
    %alpha
    alpha = 1/6;

    %%%%%%%%%%%%%%%%%%%%%%
    
    %Create Mesh
    [p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
    %Get affine mappings
    aa = getAffineCell(p,t);
    %Get affine values
    [X,Y,D] = getAffineValues( p,t,aa );
    
    %Get pseudo solution
    load(['pseudo',num2str(N)]); %comes out as x0
    bc = (p(1,:) == 0) | (p(1,:) == 1);
    pseudo = x0;
    pseudofunc = pseudo;
    pseudofunc(bc) = [];
    
    %Get true solution
    load(['soln',num2str(N)]); %comes out as x2
    uh = x2;
    uhfunc = uh;
    uhfunc(bc) = [];
    
    %Get objective functions
    opt = @(x) optfunfast(x,p,t,aa,N,alpha,X,Y,D);
	opttrue = @(x) optfuntrue(x,p,t,aa,N,X,Y,D);
    
    %Get I_h(u)
    sol = p(1,:).^( (p(2,:) - 1)./p(2,:) );
    
    bad = abs(pseudo-sol);
    good = abs(uh-sol);
    
    str1 = ['$$|\tilde{u}_h-u|$$ where $$h = 1/',num2str(N-1),'$$'];
    str2 = ['$$|u_h-u|$$ where $$h = 1/',num2str(N-1),'$$'];
    
    %[XX,YY] = meshgrid(0:1/(N-1):1,3/2:1/(N-1):5/2);
    %[MM,NN] = size(XX);
    
    %BAD = reshape(bad,MM,NN);
    
    %mesh(XX,YY,BAD);

    
    %subplot(1,2,1)
    %pdeplot(p,[],t,'xydata',bad','xystyle','interp','zdata',bad','zstyle','continuous','colorbar','off','mesh','off');
    %xlabel('$$x$$','Interpreter','latex')
    %ylabel('$$y$$','Interpreter','latex')
    %title(str1,'Interpreter','latex')
    %subplot(1,2,2)
    %pdeplot(p,[],t,'xydata',good','xystyle','interp','zdata',good','zstyle','continuous','colorbar','off','mesh','on');
    %xlabel('$$x$$','Interpreter','latex')
    %ylabel('$$y$$','Interpreter','latex')
    %title(str2,'Interpreter','latex')
    %psvals(i) = max(bad);
    %tsvals(i) = max(good);
    
    psvals(i) = opt(pseudofunc);
    tsvals(i) = opttrue(uhfunc);

    fprintf('N = %3.d:  Psuedo error = %f with rate of %f.  True error = %e with rate of %f\n',N,psvals(i),log2(psvals(max(i-1,1))/psvals(i)),tsvals(i),log2(tsvals(max(i-1,1))/tsvals(i)));
   
    
    
    
    
    
    
    
    
end