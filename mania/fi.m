function [ z ] = fi(x,p,i,n)

if i==1
    admissible_x = x < p(2);
    z = (p(2)-x)/(p(2)-p(1)).*admissible_x;
elseif i==n+1
    admissible_x = x >= p(n);
    z = (x-p(n))/(p(n+1)-p(n)).*admissible_x;
else
    admissible_x_left = (x >= p(i-1)).*(x < p(i));
    admissible_x_right = (x >= p(i)).*(x < p(i+1));
    z = (x-p(i-1))/(p(i)-p(i-1)).*admissible_x_left + ...
        (p(i+1)-x)/(p(i+1)-p(i)).*admissible_x_right;
end
    
    


end

