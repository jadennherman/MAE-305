%% MAE 305 Project 4
% Jaden Herman

clear;
clc;
format long g;

f = @(x) 5*x.^2 - 8*x;
a = 2;
b = 8;

%% Method 1: Hand calc

%% Method 2: Rectangular rule using left endpoints
% Textbook Equation (6.16)
fprintf('\nRECTANGULAR RULE (LEFT ENDPOINTS)\n');
fprintf('Intervals       Integral\n');
for n = [10 100 200]
    h = (b-a)/n;
    x = a:h:b;
    I = h*sum(f(x(1:end-1)));
    fprintf('%9d %16.6f\n',n,I);
end

%% Method 3: Trapezoidal rule
fprintf('\nTRAPEZOIDAL RULE\n');
fprintf('Intervals       Integral\n');
for n = [10 100 200]
    I = TrapComp(f,a,b,n);
    fprintf('%9d %16.6f\n',n,I);
end

%% Method 4: Simpson's 1/3 rule
fprintf('\nSIMPSON 1/3 RULE\n');
fprintf('Intervals       Integral\n');
for n = [10 100 200]
    I = Simpson(f,a,b,n);
    fprintf('%9d %16.6f\n',n,I);
end

%% Method 5: Simpson's 3/8 rule
% Textbook composite formula, Equation (6.29).
fprintf('\nSIMPSON 3/8 RULE\n');
fprintf('Intervals       Integral\n');
for n = [9 90 180]
    h = (b-a)/n;
    x = a:h:b;
    I = 0;
    for i = 1:3:n
        I = I + f(x(i)) + 3*f(x(i+1)) + ...
            3*f(x(i+2)) + f(x(i+3));
    end
    I = (3*h/8)*I;
    fprintf('%9d %16.6f\n',n,I);
end

%% Method 6: Gaussian quadrature
% Textbook Table 6.6, p. 283, and change of interval to [-1,1].
fprintf('\nGAUSSIAN QUADRATURE\n');
fprintf('Nodes           Integral\n');
for n = [2 4 6]
    switch n
        case 2
            nodes = [-0.577350269 0.577350269];
            weights = [1 1];
        case 4
            nodes = [-0.861136312 -0.339981044 ...
                      0.339981044  0.861136312];
            weights = [0.347854845 0.652145155 ...
                       0.652145155 0.347854845];
        case 6
            nodes = [-0.932469514 -0.661209386 -0.238619186 ...
                      0.238619186  0.661209386  0.932469514];
            weights = [0.171324492 0.360761573 0.467913935 ...
                       0.467913935 0.360761573 0.171324492];
    end
    x = (b-a)/2*nodes + (a+b)/2;
    I = (b-a)/2*sum(weights.*f(x));
    fprintf('%9d %16.3f\n',n,I);
end

%% Textbook TrapComp, p. 268
function I = TrapComp(f,a,b,n)
% Composite trapezoidal rule applied to n equal-length subintervals
h = (b-a)/n; x = a:h:b;
y = f(x);
I = (y(1) + 2*sum(y(2:end-1)) + y(end))*h/2;
end

%% Textbook Simpson, pp. 270-271
function I = Simpson(f,a,b,n)
% Composite Simpson's 1/3 rule; n must be even
h = (b-a)/n; x = a:h:b; I = 0;
for i = 1:2:n,
    I = I + f(x(i)) + 4*f(x(i+1)) + f(x(i+2));
end
I = (h/3)*I;
end