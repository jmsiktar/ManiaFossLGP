function [ z ] = addNonUnifBoundaryData( v,p1,p2,bc )
%Puts 0 as the boundary column on the y axis and 1 as the boundary column
%on the line x=1;
%Here p1 = {x=0}, p2 = {x=1}, bc = p1 \cup p2;

z = zeros(size(bc'));
z(~bc) = v;
z(p1) = zeros(1,nnz(p1));
z(p2) = ones(1,nnz(p2));
z = z';
end