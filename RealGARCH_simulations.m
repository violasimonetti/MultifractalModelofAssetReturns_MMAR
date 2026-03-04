% Simulation of Realized GARCH model
clear;
clc;

% Parameters
T = 5000;
w = 0.04;
beta = 0.55;
gamma = 0.41;
xi = -0.18;
phi = 1.04;
sigma_u = 0.38;
tau_1 = -0.07;
tau_2 = 0.07;
nu = 7;

% Initialize vectors
log_h = zeros(T+1,1);
r = zeros(T+1,1);
log_x = zeros(T+1,1);

% Innovations (normal)
% z = randn(T+1,1);
% u = sigma_u*randn(T+1,1);

% Innovations (t-distributed)
z = trnd(nu, T + 1,1);
z = z / sqrt(nu/(nu-2));
u = trnd(nu, T + 1,1);
u = (u/sqrt(nu/(nu-2))) * sigma_u;

% Initialize with unconditional mean (assuming stationarity)
log_h(1) = ((1-beta)*xi+phi*w)/(1-beta-phi*gamma);
log_x(1) = w/(1-beta)+gamma*(((1-beta)*xi+phi*w)/(1-beta-phi*gamma));

% Path
for t=2:T
    log_h(t) = w + beta*log_h(t-1)+gamma*log_x(t-1);
    log_x(t) = xi + phi*log_h(t)+tau_1*z(t)+tau_2*(z(t)^2-1)+u(t);
    r(t) = sqrt(exp(log_h(t)))*z(t);
end

X = cumsum(r);

% Plot log prices and log returns
edges = 1:T;
r = r(2:(T+1));
X = X(2:(T+1));

figure;
plot(edges, X, 'k');
title('RealGARCH(1,1): Log Prices');
xlabel('t'); ylabel('X(t)');
grid on;

figure;
plot(edges, r, 'k');
xlabel('t'); ylabel('r');
title('RealGARCH(1,1) returns');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(r.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('RealGARCH(1,1): Autocorrelation of Squared Returns');
grid on;

N = length(r);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;

















