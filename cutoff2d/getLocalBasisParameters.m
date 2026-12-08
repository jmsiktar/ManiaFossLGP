function [ M,y ] = getLocalBasisParameters( triangle_matrix )
%Create the local basis parameters for getLocalBasis
%basis = M*v(y)';


N = size(triangle_matrix,2);

%Create basis output
%basis = zeros(3,N);

%Local block matrix
%matrix is acutally = [1 0 0 
%                     -1 1 0 
%                     -1 0 1];
matrix = [1 -1 1 -1 1];

%Allocate triangle index vector
y = zeros(3*N,1);

%Allocate sparse constructs
spi = zeros(1,5*N);
spj = zeros(1,5*N);
sps = repmat(matrix,1,N);

count = 1;
for triangle = 1:N
    
        id1 = 3*(triangle-1)+1;
        id2 = id1+1;
        id3 = id2+1;
    
        spi(count:count+4) = [id1 id2 id2 id3 id3];
        spj(count:count+4) = [id1 id1 id2 id1 id3];
        count = count + 5;
        %Assemble basis matrix
        %matrix = zeros(3);
        %rhs = zeros(3,1);
        triangle_point_indicies = triangle_matrix(1:3,triangle);
        %point1 = point_matrix(:,triangle_point_indicies(1));
        %for i = 1:3
        %    point = point_matrix(:,triangle_point_indicies(i));
        %    rhs(i) = v(triangle_point_indicies(i));
        %    matrix(i,:) = [1 aa(1,triangle)*(point(1)-point1(1))+aa(3,triangle)*(point(2)-point1(2)) aa(2,triangle)*(point(1)-point1(1))+aa(4,triangle)*(point(2)-point1(2)) ];
        %end

        %solve system
        %basis(:,triangle) = matrix*v(triangle_point_indicies)';
        y(3*(triangle-1)+1:3*triangle) = triangle_point_indicies;
end
M = sparse(spi,spj,sps,3*N,3*N);

%matrix = [1 0 0;-1 1 0;-1 0 1];

end

