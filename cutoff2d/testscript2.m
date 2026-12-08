%Testing convergence rate of || I_h(u)^(y/(y-1)) - u^(y/y-1)
%||_{L^2(\W)}^2

%Gaussian Quadrature points and weights
intp = ...
    [0.333333333333330   0.459292588292720   0.459292588292720   0.081414823414550   0.170569307751760   0.170569307751760   0.658861384496480 ...
    0.050547228317030   0.050547228317030   0.898905543365940   0.263112829634640   0.728492392955400   0.008394777409960   0.728492392955400 ...
    0.263112829634640   0.008394777409960; 
    0.333333333333330   0.459292588292720   0.081414823414550   0.459292588292720   0.170569307751760   0.658861384496480   0.170569307751760 ...
    0.050547228317030   0.898905543365940   0.050547228317030   0.728492392955400   0.008394777409960   0.263112829634640   0.263112829634640 ...
    0.008394777409960   0.728492392955400];

intw = ...
    [0.144315607677790   0.095091634267280   0.095091634267280   0.095091634267280   0.103217370534720   0.103217370534720   0.103217370534720 ...
    0.032458497623200   0.032458497623200   0.032458497623200   0.027230314174430   0.027230314174430   0.027230314174430   0.027230314174430 ...
    0.027230314174430   0.027230314174430]/2;

vals = zeros(1,20);
for i=1:7
    
    %Get N
    N = 2*2^i;
    
    %alpha
    alpha = 1/2;

    %%%%%%%%%%%%%%%%%%%%%%

    %Create Mesh
    [p,e,ee,t] = createMesh(0,1,3/2,5/2,N);
    %Get affine mappings
    aa = getAffineCell(p,t);
    
    %Get I_h u
    v = p(1,:).^( (p(2,:)-1)./p(2,:) );
    
    %Get basis
    basis = getLocalBasis(v,p,t,aa);
    
    %Allocate integral
    z = 0;
    
    NN = size(t,2);
    for triangle=1:NN
        point1 = p(:,t(1,triangle));
        M = reshape(aa(:,triangle),2,2); %K -> K'
        Minv = inv(M); %K' -> K by Minv[x;y] + p1;
        determ = abs(det(Minv));

        %Get affine points that live on K
        affinepoints = M\intp + repmat(point1,1,size(intp,2));
        x = affinepoints(1,:);
        y = affinepoints(2,:);

        %Create function values for v
        vvals = abs(basis(1,triangle) + basis(2,triangle)*intp(1,:) + basis(3,triangle)*intp(2,:));
        
        %Get integral on triangle K'
        integrand = (vvals.^(y ./ (y-1) ) - x).^2;
        
        z = z + determ*sum(intw.*integrand);
    end    
    vals(i) = z;
    
    fprintf('N = %10.d: L2 error is %e with rate of %f\n',N,vals(i),log2(vals(max(i-1,1))/vals(i)));
end

