function [ z ] = f(x,v,p)
%Create finite element function

n = size(p,2)-1;
z = zeros(size(x));
for i=1:n+1
    q = fi(x,p,i,n); %FEIntegral file
    z = z + v(i)*q;
end
end

