function [ point_matrix, edge_matrix, edge_data, triangle_matrix ] = createNonUnifMesh( X, Y )
%Creates triangular mesh with nodes at meshgrid(X,Y)
X = X(:);
Y = Y(:);
M = size(X,1);
N = size(Y,1);


%point_matrix = zeros(2,N*M);
triangle_matrix = zeros(4,2*(N-1)*(M-1));
edge_data = cell(1,2*(N-1)*(M-1));
edge_matrix = [];

%Create points
%for i=1:N %yval
%    for j=1:M %xval
%        place = (i-1)*N+j;
%        xval = x0 + (x1-x0)*(j-1)/(N-1);
%        yval = y0 + (y1-y0)*(i-1)/(N-1);
%        point_matrix(:,place) = [xval;yval];
%    end
%end

[XX,YY] = meshgrid(X,Y);
XX = XX';
YY = YY';
XX = XX(:);
YY = YY(:);
point_matrix = [XX';YY'];

FEedgecounter = 1;
tempedgedata = zeros(7,3);
%Create triangle/edge matrix
for i=1:N-1 %yrow
    for j=1:M-1 %xrow
        for k=1:2 %two positions
            place = 2*((i-1)*(M-1)+j)+(k-2);
            if k==1
                point1 = (i-1)*M+j;
                point2 = point1 + 1;
                point3 = point1 + M;
                
%                 %Edge data
%                 tempedgedata = ...
%                     [point1         , point2   , point3 ; ...
%                      point2         , point3   , point1 ; ...
%                      place-2*(M-1)+1, place+1  , place-1; ...
%                      0              , 1/sqrt(2), -1     ; ...
%                      -1             , 1/sqrt(2),  0     ; ...
%                      0              , 1        ,  0     ; ...
%                      0              , 0        ,  0      ];
%                  
%                  if i==1
%                      tempedgedata(3,1) = 0;
%                      tempedgedata(6,1) = 1;
%                      tempedgedata(7,1) = 1;
%                  end
%                  if j==1
%                      tempedgedata(3,3) = 0;
%                      tempedgedata(6,3) = 1;
%                      tempedgedata(7,3) = 1;
%                  end   
            else
                point1 = i*M+(j+1);
                point2 = point1 - 1;
                point3 = point1 - M;
                
%                 %Edge data
%                 tempedgedata = ...
%                     [point1         , point2   , point3 ; ...
%                      point2         , point3   , point1 ; ...
%                      place+2*(M-1)-1, place-1  , place+1; ...
%                      0              ,-1/sqrt(2),  1     ; ...
%                      1              ,-1/sqrt(2),  0     ; ...
%                      1              , 0        ,  1     ; ...
%                      0              , 0        ,  0      ];
%                  
%                  if i==N-1
%                      tempedgedata(3,1) = 0;
%                      tempedgedata(6,1) = 1;
%                      tempedgedata(7,1) = 1;                     
%                  end
%                  if j==N-1
%                      tempedgedata(3,3) = 0;
%                      tempedgedata(6,3) = 1;
%                      tempedgedata(7,3) = 1;                     
%                  end
            end
            
            triangle_matrix(:,place) = [point1;point2;point3;1];
            edge_data{1,place} = tempedgedata;
            
            %Create edges
            if (i==1) && (k==1)
                edge_matrix(:,FEedgecounter) = [point1;point2];
                FEedgecounter = FEedgecounter + 1;
            end
            if (i==N-1) && (k==2)
                edge_matrix(:,FEedgecounter) = [point1;point2];
                FEedgecounter = FEedgecounter + 1;
            end
            if (j==1) && (k==1)
                edge_matrix(:,FEedgecounter) = [point1;point3];  
                FEedgecounter = FEedgecounter + 1;
            end
            if (j==M-1) && (k==2)
                edge_matrix(:,FEedgecounter) = [point1;point3];                
                FEedgecounter = FEedgecounter + 1;
            end
        end
    end
end


end

