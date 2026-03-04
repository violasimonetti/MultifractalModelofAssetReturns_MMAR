% Simulation of EGARCH model
clear;
clc;

% Parameters
T = 5000;
a = -10;
beta = 0.93;
w = a*(1-beta);
theta = -0.12;
gam = 0.16;
nu = 10;

% Define function of innovation
z = trnd(nu, T+1, 1);
z = z/(sqrt(nu/(nu-2)));
exp_z = 2*(nu/(1-nu))*(gamma((nu+1)/2)/(sqrt(nu*pi)*gamma(nu/2)));
ln_h = zeros(T+1,1);
h = zeros(T+1,1);
eps = zeros(T+1,1);

h(1) = 0.01;

% Construct path
for t = 2:T
    ln_h(t)=w+beta*log(h(t-1))+gam*(abs(z(t-1))-exp_z)+theta*z(t-1);
    h(t)=exp(ln_h(t));
    eps(t)=sqrt(h(t))*z(t);
end

X = cumsum(eps);

X = X(2:(t+1));
eps = eps(2:(T+1));

% Plot log prices and returns
edges = 1:T;

figure;
plot(edges, X, 'k');
title('EGARCH(1,1): Log Prices');
xlabel('t'); ylabel('X(t)');
grid on;

figure;
plot(edges, eps, 'k');
xlabel('t'); ylabel('r');
title('EGARCH(1,1) returns');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(eps.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('EGARCH(1,1): Autocorrelation of Squared Returns');
grid on;

N = length(eps);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;



















