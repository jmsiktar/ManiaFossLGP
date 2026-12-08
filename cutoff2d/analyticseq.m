function [ z ] = analyticseq( x,y,k,p )
%Analytic sequence described in Foss's paper
[size_x,size_y] = size(x);

m = 14;
p1 = 3/2;
p2 = 5/2;

x = reshape(x,1,size_x*size_y);
y = reshape(y,1,size_x*size_y);

%Divide into five subdomains
W1 = ( (p + 1/k) < y ) & ( y <= p2 );
W2 = (( p <= y ) & ( y <= (p+1/k) )) & (( 0 <= x ) & ( x <= (-y + (p+1/k) ) ));
W3 = (( p <= y ) & ( y <= (p+1/k) )) & (( (-y + (p+1/k)) < x ) & ( x <= 1 ));
W4 = (( p1 <= y ) & ( y < p )) & (( 0 <= x ) & ( x <= 1/k ));
W5 = (( p1 <= y ) & ( y < p )) & (( 1/k < x ) & ( x <= 1 ));

%W = reshape(W3,size_x,size_y);

%W = reshape(1.*W1 + 2.*W2 + 3.*W3 + 4.*W4 + 5.*W5,size_x,size_y);
%W = reshape(W1 + W2 + W3 + W4 + W5,size_x,size_y);

l = @(y)  ( (p-1)*m )/( (m-1)*p ) + k*( (p+1/k-1)/(p+1/k) - ( (p-1)*m )/( (m-1)*p ) )*(y-p);
L = reshape(l(y),size_x,size_y);

%Output
Z = cell(1,5);
Z{1} = x.^( (y-1)./y ).*W1;
Z{2} = (-y + (p+1/k) ).^(l(y)-1).*x.*W2;
Z{3} =  x.^( l(y) ).*W3;
Z{4} = ((1/k)*ones(1,size_x*size_y)).^( ( (y-1)*m )./( (m-1)*y ) -1 ).*x.*W4;
Z{5} = x.^( ( (y-1)*m )./( (m-1)*y ) ).*W5;

%Removing NaNs
for i=1:5
   Z{i}(isnan(Z{i})) = 0;
end

%Gluing values on all subdomains
z = Z{1};
for i=2:5
   z = z + Z{i}; 
end
z = reshape(z,size_x,size_y);

end

