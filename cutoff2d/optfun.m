function [ z ] = optfun( v,p,t,aa,N,alpha)
%Objective function for 2d cutoff problem

%Add boundary nodal values
v = addBoundaryData(v,N);

%Get basis
basis = getLocalBasis(v,p,t,aa);

%Get v_x,v_y
vx = basis(2,:).*aa(1,:) + basis(3,:).*aa(2,:);

upper = vx > N^alpha;
lower = vx < -(N^alpha);
middle = ~upper & ~lower;
vx = upper*(N^alpha) - lower*(N^alpha) + middle.*vx;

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
    
    %Get integrand
    integrand = vx(triangle)^14*(y./(y-1)).^14 .* vvals.^( (14-3*y)./(y-1) ).*(vvals.^(y./(y-1)) - x).^2;
    
    z = z + determ*sum(intw.*integrand);
    
end

z = 66*(13/14)^14 * z;

end

