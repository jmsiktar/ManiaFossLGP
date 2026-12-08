%Testing cuttoff functional on Analytic approximation


startval = 5;
endval = 9;
gap = endval-startval+1;
vals = zeros(1,gap);
truevals = zeros(1,gap);
rates = 0;
for i=startval:endval
    
    %Get N
    N = 2*2^i+1;
    
    %alpha
    %alpha = (1/6)+(1/4);
    %alpha = 0.456905396072351; %supposedly optimal alpha for p=2 convergence
    %alpha = 0.450828418224316; %average between threshold for analytic and true
    %alpha = 0.447024721403995; %analytic threshold
    alpha = 0.454632371221106; %true soln threshold
    %alpha = 0.50; %too high
    %%%%%%%%%%%%%%%%%%%%%%

    %Create Mesh
    %[p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
    
    %Non uniform mesh
%     xp = 0.1;
%     yp1 = 2;
%     yp2 = 2.1;
%     xmesh1 = 0:1/(7*N):xp;
%     xmesh2 = xp:1/(N/1):1;
%     ymesh1 = 3/2:1/(N/1.5):yp1;
%     ymesh2 = yp1:1/(7*N):yp2;
%     ymesh3 = yp2:1/(N/1.5):5/2;
%     xmesh = [xmesh1,xmesh2(2:end),1];
%     ymesh = [ymesh1,ymesh2(2:end),ymesh3(2:end),5/2];

    %Uniform Mesh
    xmesh = 0:1/N:1;
    ymesh = 3/2:1/N:5/2;
    
    %Check if last point is counted twice
    if abs(xmesh(end-1)-xmesh(end)) < eps
        xmesh(end) = [];
    end
    if abs(ymesh(end-1)-ymesh(end)) < eps
        ymesh(end) = [];
    end
    
    clear xmesh1 xmesh2 ymesh1 ymesh2 ymesh3
    [p,e,ee,t] = createNonUnifMesh(xmesh,ymesh);
    %[p,e,ee,t] = createNonUnifMesh(0:1/(N-1):1,3/2:1/(N-1):5/2);
    %Get affine mappings
    %aa2 = getAffineCell(p,t);
    [X,Y,D,aa] = getAffineValues( p,t );
    %Get basis parameters
    [basisM,basisy] = getLocalBasisParameters( t );
    
%     try
%         load(strcat('~/Documents/data/adaptivemeshn',num2str(i),'.mat'));
%     catch
%         fprintf('Could not load precomputed values.  Computing them now...');
%         [X,Y,D,aa] = getAffineValues( p,t );
%         %Get basis parameters
%         [basisM,basisy] = getLocalBasisParameters( t ); 
%         save(strcat('~/Documents/data/adaptivemeshn',num2str(i),'.mat'),'X','Y','D','aa','basisM','basisy');
%         fprintf(' Done!\n');
%     end
    
    x = p(1,:);
    y = p(2,:);
    
    %x0 = x.^( (y-1)./y );
    x0 = analyticseq(x,y,2*N,2.0);
    p1 = (p(1,:) == 0);
    p2 = (p(1,:) == 1);
    bc = (p(1,:) == 0) | (p(1,:) == 1);
    x0(bc) = [];
    
    x1 = x.^( (y-1)./y );
    x1(bc) = [];
    
    %Objective function
    opt = @(x) optfunfast( x,p,t,aa,N,alpha,X,Y,D,basisM,basisy,p1,p2,bc);
    
    analyticfval = opt(x0);
    truefval = opt(x1);
    
    vals(i) = abs(opt(x0)-1/2);
    truevals(i) = opt(x1);
    if i > startval
        rates = rates + log2(vals(max(i-1,1))/vals(i));
    end
    if analyticfval > truefval
        status = 'True';
    else
        status = 'False';
    end
    %fprintf('N = %10.d: error = %e with rate of of %f\n',N,vals(i),log2(vals(max(i-1,1))/vals(i)));
    fprintf('N = %5.d: analytic value = %f, error = %e, rate = %f; True value = %e, error = %e, rate = %f.  Analytic > TrueSoln? %s\n',N,analyticfval,vals(i),log2(vals(max(i-1,1))/vals(i)),truefval,truevals(i),log2(truevals(max(i-1,1))/truevals(i)),status);
end

%for i=1:7
%    N = 2*2^i;
%    
%end