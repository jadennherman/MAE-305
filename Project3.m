%% MAE 305 Project 3
% Textbook functions from Esfandiari, 2nd edition, Chapter 5
% All functions at the end of this script

clear;
clc;
close all;
format long g;

%% Given data
time = [1 2 3 4 5 6 7 8 10 15];
lengthData = [10 17 18 25 28 30 30 33 37 41];
timeEstimate = [4.5 9];

fprintf('\n============================================================\n');
fprintf('MAE 305 PROJECT 3\n');
fprintf('All ten assigned data points are used by every method.\n');

fprintf('\nGiven data\n');
fprintf(' Time (sec)    Length (in)\n');
for i = 1:length(time)
    fprintf('%10.2f %14.2f\n',time(i),lengthData(i));
end

%% (a) Linear regression method
% Textbook function LinearRegression, pages 165-166.
fig = figure('Visible','off');
[a1Linear,a0Linear] = LinearRegression(time,lengthData);
close(fig);
linearEstimate = a1Linear*timeEstimate + a0Linear;
linearFit = a1Linear*time + a0Linear;
[linearSSE,linearR2] = fitStatistics(lengthData,linearFit);

%% (b) Exponential function
% Textbook linearization: ln(y) = b*x + ln(a), page 167.
fig = figure('Visible','off');
[bExponential,lnAExponential] = LinearRegression(time,log(lengthData));
close(fig);
aExponential = exp(lnAExponential);
exponentialEstimate = aExponential*exp(bExponential*timeEstimate);
exponentialFit = aExponential*exp(bExponential*time);
[exponentialSSE,exponentialR2] = ...
    fitStatistics(lengthData,exponentialFit);

%% (c) Power function
% Textbook linearization: log(y) = b*log(x) + log(a), page 167.
fig = figure('Visible','off');
[bPower,logAPower] = LinearRegression(log10(time),log10(lengthData));
close(fig);
aPower = 10^logAPower;
powerEstimate = aPower*timeEstimate.^bPower;
powerFit = aPower*time.^bPower;
[powerSSE,powerR2] = fitStatistics(lengthData,powerFit);

%% (d) Saturation function
% Textbook linearization: 1/y = b*(1/x) + a, page 168.
fig = figure('Visible','off');
[bSaturation,aSaturation] = ...
    LinearRegression(1./time,1./lengthData);
close(fig);
saturationEstimate = timeEstimate./ ...
    (aSaturation*timeEstimate + bSaturation);
saturationFit = time./(aSaturation*time + bSaturation);
[saturationSSE,saturationR2] = fitStatistics(lengthData,saturationFit);

%% (e) Polynomial regression
% The textbook-provided polynomial regression routine is the quadratic
% least-squares regression function on pages 174-175.
fig = figure('Visible','off');
[a2Polynomial,a1Polynomial,a0Polynomial] = ...
    QuadraticRegression(time,lengthData);
close(fig);
polynomialEstimate = a2Polynomial*timeEstimate.^2 + ...
    a1Polynomial*timeEstimate + a0Polynomial;
polynomialFit = a2Polynomial*time.^2 + ...
    a1Polynomial*time + a0Polynomial;
[polynomialSSE,polynomialR2] = fitStatistics(lengthData,polynomialFit);

%% (f) Lagrange polynomial
% Textbook function LagrangeInterp, page 181.
lagrangeEstimate = zeros(size(timeEstimate));
for i = 1:length(timeEstimate)
    lagrangeEstimate(i) = ...
        LagrangeInterp(time,lengthData,timeEstimate(i));
end

%% (g) Newton divided-difference polynomial
% Textbook function NewtonInterp, page 187.
newtonEstimate = zeros(size(timeEstimate));
for i = 1:length(timeEstimate)
    newtonEstimate(i) = ...
        NewtonInterp(time,lengthData,timeEstimate(i));
end

%% Print equations, fit statistics, and requested estimates
fprintf('\n============================================================\n');
fprintf('REGRESSION EQUATIONS AND FIT STATISTICS\n');
fprintf('Linear:       L(t) = %.12f*t + %.12f\n', ...
    a1Linear,a0Linear);
fprintf('Exponential:  L(t) = %.12f*exp(%.12f*t)\n', ...
    aExponential,bExponential);
fprintf('Power:        L(t) = %.12f*t^(%.12f)\n', ...
    aPower,bPower);
fprintf('Saturation:   L(t) = t/(%.12f*t + %.12f)\n', ...
    aSaturation,bSaturation);
fprintf('Polynomial:   L(t) = %.12f*t^2 + %.12f*t + %.12f\n', ...
    a2Polynomial,a1Polynomial,a0Polynomial);

fprintf('\n%-24s %16s %16s\n','Regression method','SSE','R-squared');
fprintf('%-24s %16.8f %16.10f\n','Linear',linearSSE,linearR2);
fprintf('%-24s %16.8f %16.10f\n','Exponential', ...
    exponentialSSE,exponentialR2);
fprintf('%-24s %16.8f %16.10f\n','Power',powerSSE,powerR2);
fprintf('%-24s %16.8f %16.10f\n','Saturation', ...
    saturationSSE,saturationR2);
fprintf('%-24s %16.8f %16.10f\n','Polynomial (quadratic)', ...
    polynomialSSE,polynomialR2);

fprintf('\n============================================================\n');
fprintf('ESTIMATED LENGTHS\n');
fprintf('%-28s %18s %18s\n','Method','L(4.5 sec), in','L(9 sec), in');
fprintf('%-28s %18.10f %18.10f\n','Linear regression',linearEstimate);
fprintf('%-28s %18.10f %18.10f\n','Exponential function', ...
    exponentialEstimate);
fprintf('%-28s %18.10f %18.10f\n','Power function',powerEstimate);
fprintf('%-28s %18.10f %18.10f\n','Saturation function', ...
    saturationEstimate);
fprintf('%-28s %18.10f %18.10f\n','Polynomial regression', ...
    polynomialEstimate);
fprintf('%-28s %18.10f %18.10f\n','Lagrange polynomial', ...
    lagrangeEstimate);
fprintf('%-28s %18.10f %18.10f\n','Newton divided difference', ...
    newtonEstimate);

%% Determine and plot the best regression curve
regressionSSE = [linearSSE exponentialSSE powerSSE ...
    saturationSSE polynomialSSE];
regressionNames = {'Linear regression','Exponential function', ...
    'Power function','Saturation function','Polynomial regression'};
[bestSSE,bestIndex] = min(regressionSSE);

fprintf('\n============================================================\n');
fprintf('BEST FIT CURVE\n');
fprintf('Selected by the smallest original-data SSE.\n');
fprintf('Best regression method: %s\n',regressionNames{bestIndex});
fprintf('Best SSE = %.12f\n',bestSSE);

timePlot = linspace(min(time),max(time),500);
switch bestIndex
    case 1
        lengthPlot = a1Linear*timePlot + a0Linear;
    case 2
        lengthPlot = aExponential*exp(bExponential*timePlot);
    case 3
        lengthPlot = aPower*timePlot.^bPower;
    case 4
        lengthPlot = timePlot./ ...
            (aSaturation*timePlot + bSaturation);
    case 5
        lengthPlot = a2Polynomial*timePlot.^2 + ...
            a1Polynomial*timePlot + a0Polynomial;
end

figure('Color','w');
plot(time,lengthData,'ko','MarkerFaceColor','k','MarkerSize',6);
hold on;
plot(timePlot,lengthPlot,'b-','LineWidth',2);
grid on;
xlabel('Time (sec)');
ylabel('Length (in)');
title('Best Fit Curve Using All Data Points');
legend('Given data',regressionNames{bestIndex},'Location','southeast');
saveas(gcf,'MAE305_Project3_BestFit.png');

%% Textbook function LinearRegression
% Esfandiari, 2nd edition, pages 165-166.

function [a1, a0] = LinearRegression(x,y)

n = length(x);
Sumx = sum(x); Sumy = sum(y); Sumxx = sum(x.*x); Sumxy = sum(x.*y);
den = n*Sumxx - Sumx^2;
a1 = (n*Sumxy - Sumx*Sumy)/den; a0 = (Sumxx*Sumy - Sumxy*Sumx)/den;
% Plot the data and the line fit
l = zeros(n,1); % Pre-allocate
for i = 1:n,
    l(i) = a1*x(i) + a0;    % Calculate n points on the line
end
plot(x,y,'o')
hold on
plot(x,l)
end

%% Textbook function QuadraticRegression
% Esfandiari, 2nd edition, pages 174-175.

function [a2, a1, a0] = QuadraticRegression(x,y)

n = length(x);
Sumx = sum(x); Sumy = sum(y);
Sumx2 = sum(x.^2); Sumx3 = sum(x.^3); Sumx4 = sum(x.^4);
Sumxy = sum(x.*y); Sumx2y = sum(x.*x.*y);

% Form the coefficient matrix and the vector of right-hand sides
A = [n Sumx Sumx2;Sumx Sumx2 Sumx3;Sumx2 Sumx3 Sumx4];
b = [Sumy;Sumxy;Sumx2y];
w = A\b;   % Solve for the coefficients
a2 = w(3); a1 = w(2); a0 = w(1);
% Plot the data and the quadratic fit
xx = linspace(x(1),x(end)); % Generate 100 points for plotting purposes
p = zeros(100,1); % Pre-allocate
for i = 1:100,
   p(i) = a2*xx(i)^2 + a1*xx(i) + a0; % Calculate 100 points
end
plot(x,y,'o')
hold on
plot(xx,p)
end

%% Textbook function LagrangeInterp
% Esfandiari, 2nd edition, page 181.

function yi = LagrangeInterp(x,y,xi)

n = length(x);
L = zeros(1,n); % Pre-allocate
for i = 1:n,
    L(i) = 1;
    for j = 1:n,
         if j ~= i,
             L(i) = L(i)*(xi - x(j))/(x(i) - x(j));
         end
    end
end
yi = sum(y.*L);
end

%% Textbook function NewtonInterp
% Esfandiari, 2nd edition, page 187.

function yi = NewtonInterp(x,y,xi)

n = length(x);
a = zeros(1,n);     % Pre-allocate
a(1) = y(1);
DivDiff = zeros(1,n-1);     % Pre-allocate
for i = 1:n-1,
  DivDiff(i,1) = (y(i+1) - y(i))/(x(i+1) - x(i));
end
for j = 2:n-1,
     for i = 1:n-j,
           DivDiff(i,j) = (DivDiff(i+1,j-1) - DivDiff(i,j-1))/(x(j+i) - x(i));
     end
end
for k = 2:n,
    a(k) = DivDiff(1,k-1);
end
yi = a(1);
xprod = 1;
for m = 2:n,
    xprod = xprod*(xi - x(m-1));
    yi = yi + a(m)*xprod;
end
end

%% Project helper for regression comparison

function [SSE,R2] = fitStatistics(y,yFit)
SSE = sum((y-yFit).^2);
SST = sum((y-mean(y)).^2);
R2 = 1-SSE/SST;
end
