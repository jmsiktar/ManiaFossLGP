function [ rates ] = analyticopt( alpha )

startval = 3;
endval = 6;
gap = endval-startval+1;
vals = zeros(1,gap);
rates = 0;
for i=startval:endval
    
    %Get N
    N = 2*2^i+1;

    %%%%%%%%%%%%%%%%%%%%%%

    %Create Mesh
    %[p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
    xp = 0.1;
    yp1 = 2;
    yp2 = 2.1;
    xmesh1 = 0:1/(7*N):xp;
    xmesh2 = xp:1/N:1;
    ymesh1 = 3/2:1/(N/2):yp1;
    ymesh2 = yp1:1/(7*N):yp2;
    ymesh3 = yp2:1/(N/2):5/2;
    xmesh = [xmesh1,xmesh2(2:end),1];
    ymesh = [ymesh1,ymesh2(2:end),ymesh3(2:end),5/2];
    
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
    
    
    try
        load(strcat('data/adaptivemeshn',num2str(i),'.mat'));
    catch
        fprintf('Could not load precomputed values.  Computing them now...');
        [X,Y,D,aa] = getAffineValues( p,t );
        %Get basis parameters
        [basisM,basisy] = getLocalBasisParameters( t ); 
        fprintf(' Done!\n');
    end

    x = p(1,:);
    y = p(2,:);
    
    x0 = x.^( (y-1)./y );
    %x0 = analyticseq(x,y,3*N,2.0);
    p1 = (p(1,:) == 0);
    p2 = (p(1,:) == 1);
    bc = (p(1,:) == 0) | (p(1,:) == 1);
    x0(bc) = [];
    
    %Objective function
    opt = @(x) optfunfast( x,p,t,aa,N,alpha,X,Y,D,basisM,basisy,p1,p2,bc);
    
    %vals(i) = abs(opt(x0)-0.5);
    vals(i) = abs(opt(x0));
    if i > startval
        rates = rates + log2(vals(max(i-1,1))/vals(i));
    end
    %fprintf('N = %10.d: error = %e with rate of of %f\n',N,vals(i),log2(vals(max(i-1,1))/vals(i)));
end
    rates = rates^2;

end

