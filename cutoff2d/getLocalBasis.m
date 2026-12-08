function [ basis ] = getLocalBasis( v,  point_matrix, triangle_matrix, aa )
%Create the local basis coordinates w.r.t the simplex domain K
%Local basis functions: 1, x, y;
%aa = affine_mappings


N = size(triangle_matrix,2);

%Create basis output
basis = zeros(3,N);

for triangle = 1:N
        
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
        matrix = [1 0 0;-1 1 0;-1 0 1];

        %solve system
        basis(:,triangle) = matrix*v(triangle_point_indicies)';
end

end

