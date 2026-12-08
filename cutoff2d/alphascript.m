%Script to determine optimal alpha for p=2.0


options = optimoptions(@fminunc,'Display','iter-detailed','TolFun',1e-14);
x0 = 1/4 + 1/6;
x = fminunc(@(x) analyticopt(x),x0,options);
disp(analyticopt(x));
