function [ z ] = addBoundaryData( v,N )
%Puts 0 as the boundary column on the y axis and 1 as the boundary column
%on the line x=1;
z = zeros(1,N*N);

for i=1:N
    z(N*(i-1)+1:N*i) = [0 v((i-1)*(N-2)+1:i*(N-2)) 1];
end

end

