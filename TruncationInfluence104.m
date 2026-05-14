%% NW 150505
% Rolling Covariance/Correlation matrix from empirical data
% Gaussian Window optional

%% Data read-in
%ver
clear;clc;

%set global commands for font size and line width
size_font=12;
size_line=2;

set(0,'DefaultAxesFontSize',size_font,'DefaultTextFontSize',size_font);
set(0,'defaultlinelinewidth',size_line)

%specify directoy with the files
cd('J:\GRP04\Risikomanagement & Analytics\Administration\RE Team\Praktikanten\Wesselhoefft\Mean - Truncation Influence')

%% Truncated

trunc=500
% % of deleted datapoints max

%% Possible ret overwrite with simulated data

a=0.07
b=0.25
dist=1

if dist==1 % empirical
load prices.mat

ret_1=price2ret(prices); % log return calculation
ret_1(sum((ret_1==0),2)>0,:) = [];

ret_normed=(ret_1-mean(ret_1))./std(ret_1);
ret_rescaled=(ret_normed.*b)+a;
  
ret=ret_rescaled;
A=length(ret); % number of simulations for each calculation

end

if dist~=1 % when not empirical, set simulation paramters
A=10^4 % number of simulations for each calculation
n=10^3 % number of calculations
end

if dist==2 % Normal
for i=1:n
ret(:,i)=a+b*randn(A,1);
end
end

if dist==3 % Cauchy
for i=1:n
ret(:,i)=a+b*trnd(1,A,1);
end
end

if dist==4 % Student
for i=1:n
ret(:,i)=a+b*trnd(3,A,1);
end
end

if dist==5 % Laplace
lambda=1
for i=1:n
ret(:,i)=a+b*(exprnd(lambda,A,1)-exprnd(lambda,A,1));
end
end

if dist==6 % Lognormal
for i=1:n
ret_raw=lognrnd(a,b,A,1);
ret_raw2=(ret_raw-mean(ret_raw))./std(ret_raw);
ret(:,i)=a+b.*ret_raw2;
end
end
ret_sorted=sort(ret,1);

%% Hist

hist(ret(:,1),40)
xlabel('Simulated Returns');ylabel('Frequency')
mean(ret(:,1))
std(ret(:,1))

%% Fit generalized pareto shape parameter

obj=paretotails(ret(:,1),0.1,0.9);
para_lowertail=lowerparams(obj)
para_uppertail=upperparams(obj)

% When k = 0 and theta = 0, the GP is equivalent to the exponential distribution. 
% When k > 0 and theta = sigma/k, the GP is equivalent to a Pareto distribution with 
% a scale parameter equal to sigma/k and a shape parameter equal to 1/k. 
%The mean of the GP is not finite when k ? 1, and the variance is not finite when k ? 1/2.

%% Both sides
%{
ret_sorted=sort(ret);

for i=2:trunc
    mu_trunc(i)=mean(ret_sorted(i*A/5000:end-i*A/5000))';
end

plot(mu_trunc)
%}
%% Right side
for j=1:n
for i=1:trunc
    mu_trunc_right(j,i)=mean(ret_sorted(1:end-round(i*A/10000),j),1)';
end
end

%% Left side
for j=1:n
for i=1:trunc
    mu_trunc_left(j,i)=mean(ret_sorted(1+i*round(A/10000):end,j),1)';
end
end
%% Figure

subplot(1,2,1)
plot(median(mu_trunc_right));hold all;
plot(quantile(mu_trunc_right,0.05));
plot(quantile(mu_trunc_right,0.95));
plot(mean(mu_trunc_right));
xlabel('Basispoints of deleted data')
ylabel('\mu')
title('Deleting datapoints in the right tail')
legend('median(\mu)','z05(\mu)','z95(\mu)','mean(\mu)')

subplot(1,2,2)
plot(median(mu_trunc_left));hold all;
plot(quantile(mu_trunc_left,0.05));
plot(quantile(mu_trunc_left,0.95));
plot(mean(mu_trunc_left));
xlabel('Basispoints of deleted data')
ylabel('\mu')
title('Deleting datapoints in the left tail')
legend('median(\mu)','z05(\mu)','z95(\mu)','mean(\mu)')

%% For empirical distribution

%%
%{
for i=1:trunc
    mu_trunc_right(1,i)=mean(ret_sorted(1:end-round(i*A/10000),1),1)';
end

for i=1:trunc
    mu_trunc_left(1,i)=mean(ret_sorted(1+i*round(A/10000):end,1),1)';
end

subplot(1,2,1)
plot(mu_trunc_right)
xlabel('Basispoints of deleted data')
ylabel('\mu')
title('Deleting datapoints in the right tail')


subplot(1,2,2)
plot(mu_trunc_left)
xlabel('Basispoints of deleted data')
ylabel('\mu')
title('Deleting datapoints in the left tail')

%}
