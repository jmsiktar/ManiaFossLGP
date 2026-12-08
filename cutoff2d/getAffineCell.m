function [ affinemapping ] = getAffineCell( point_matrix, triangle_matrix )
%Get the affine mappings for each triangle from K to K' (K' is simplex
%element)

%READ LIKE THIS
%      |M_11|
% M =  |M_21|
%      |M_12|
%      |M_22|

affinemapping = zeros(4,size(triangle_matrix,2));

for triangle = 1:size(triangle_matrix,2)
    triangle_point_indicies = triangle_matrix(1:3,triangle);
    point_1 = point_matrix(:,triangle_point_indicies(1));
    point_2 = point_matrix(:,triangle_point_indicies(2));
    point_3 = point_matrix(:,triangle_point_indicies(3));
    affine_matrix = inv([point_2(1) - point_1(1), point_3(1) - point_1(1); ...
      point_2(2) - point_1(2),point_3(2) - point_1(2) ]);
    affinemapping(:,triangle) = reshape(affine_matrix,4,1);
end

end

