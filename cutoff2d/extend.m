function [ ] = extend( v )
%Extend the finite element function to a finer function with mesh
%size h/2

N = sqrt(size(v,2));
N2 = 2*(N-1)+1;

[p2,e2,ee2,t2] = createMesh(0,1,3/2,5/2,N2);

[X,Y] = meshgrid(0:1/(N-1):1,3/2:1/(N-1):5/2);
V = reshape(v,N,N)';
v2 = interp2(X,Y,V,p2(1,:),p2(2,:));

x0 = v2;
funname = 'solns/start/start';
savename = [funname,num2str(N2)];
save(savename,'x0');
end

