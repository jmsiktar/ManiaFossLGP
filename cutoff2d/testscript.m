%Testing cuttoff functional on I_h(u) where u = x^((y-1)/y) (nodal
%interpolant of u)

vals = zeros(1,20);
for i=1:7
    
    %Get N
    N = 2*2^i+1;
    
    %alpha
    alpha = 1/1.6;

    %%%%%%%%%%%%%%%%%%%%%%

    %Create Mesh
    [p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
    %Get affine mappings
    aa = getAffineCell(p,t);
    [X,Y,D] = getAffineValues( p,t,aa );
    
    %Objective function
    opt = @(x) optfunfast( x,p,t,aa,N,alpha,X,Y,D);

    x = p(1,:);
    y = p(2,:);
    
    x0 = x.^( (y-1)./y );
    bc = (p(1,:) == 0) | (p(1,:) == 1);
    x0(bc) = [];
    
    vals(i) = opt(x0);
    
    fprintf('N = %10.d: J_h( I_h(u) ) = %e with rate of of %f\n',N,vals(i),log2(vals(max(i-1,1))/vals(i)));
end

%for i=1:7
%    N = 2*2^i;
%    
%end