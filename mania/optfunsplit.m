function [ y ] = optfunsplit( x,p,alpha )
%n^(alpha) = h^(-alpha) 

%adding boundary conditions
x = [0 x 1];

n = size(p,2)-1;
%Create FE Derivative
deriv = (x(2:n+1)-x(1:n))./(p(2:n+1)-p(1:n));

upper = (n^(alpha) <  deriv); 
lower = ~upper; 

%disp([sum(upper) sum(lower)])

%Create Integral
integrals = FEIntegral(x,p);
%integrals = FEIntegral(x,p)+10^(-4)*(1/n)^2;

deriv = deriv.*lower + n^alpha*upper; %gives cutoff of degree alpha
%NOTE (JMS): if this line is commented out, then this gives the same
%minimum value of the functional as running optscripttrue, as expected

%temp1 = sum(lower.*(deriv.^6).*integrals);
%temp2 = n^(6*alpha)*sum(upper.*integrals);

%y = sum(deriv.^6.*integrals+abs(deriv).^(4/3).*(p(2:n+1)-p(1:n)));

y = sum(deriv.^6.*integrals);
end

