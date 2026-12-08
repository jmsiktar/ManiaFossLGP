function [ z ] = optfunfast( v,p,t,aa,N,alpha,X,Y,D,basisM,basisy,p1,p2,bc)
%Objective function for 2d cutoff problem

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

%Sizes of matrices used in quadrature calculation MM*NN
NN = size(t,2);
MM = size(intw,2);

%Add boundary nodal values
%v = addBoundaryData(v,N);
v = addNonUnifBoundaryData(v,p1,p2,bc);

%Get basis
%basis = getLocalBasis(v,p,t,aa);
basis = basisM*v(basisy)';
basis = reshape(basis,3,size(t,2));

%Get v_x,v_y
vx = basis(2,:).*aa(1,:) + basis(3,:).*aa(2,:);


if 1
upper = vx > N^alpha;
lower = vx < -(N^alpha);
middle = ~upper & ~lower;
vx = repmat(upper*(N^alpha) - lower*(N^alpha) + middle.*vx,MM,1);
else
vx = repmat(vx,MM,1);
end


intpX = repmat(intp(1,:)',1,NN);
intpY = repmat(intp(2,:)',1,NN);
intwNN = repmat(intw',1,NN);


vvals = abs( repmat(basis(1,:),MM,1) + repmat(basis(2,:),MM,1).*intpX + repmat(basis(3,:),MM,1).*intpY);

integrand = sum(intwNN.*(vx.^14.*(Y./(Y-1)).^14 .* vvals.^( (14-3*Y)./(Y-1) ).*(vvals.^(Y./(Y-1)) - X).^2));

z = 66*(13/14)^14 * sum(D.*integrand);

end

