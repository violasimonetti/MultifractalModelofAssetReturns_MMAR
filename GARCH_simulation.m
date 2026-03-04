% Simulation of GARCH model
clear;
clc;

% Parameters
b = 0.073;
zeta = 0.505;
alpha = 0.114;
beta = 0.829;
w = zeta*(1-beta);
nu = 7;
T = 5000;

% Initialize
h = zeros(T+1,1); % conditional variance
r = zeros(T+1,1); % vector of returns
h(1) = w*(1-alpha-beta);

for t = 1:T
    z = trnd(nu) / sqrt(nu / (nu - 2)); % draw from t-dist
    eps = z*sqrt(h(t));
    r(t) = b + eps; % returns
    h(t+1) = w + alpha*eps^2+beta*h(t); % conditional variance
end

X = cumsum(r); % log prices

% Plot log prices and returns
edges = 1:(T+1);

figure;
plot(edges, X, 'k');
xlim([edges(1), edges(end)]);
title('GARCH(1,1): Log Prices');
xlabel('t'); ylabel('X(t)');
grid on;

figure;
plot(edges, r, 'k');
xlim([edges(1), edges(end)]);
xlabel('t'); ylabel('r');
title('GARCH(1,1) returns');
grid on;

%% Plot of autocorrelation
maxLag = 500;
acf_sq = autocorr(r.^2, 'NumLags', maxLag);
lags = 0:maxLag;

figure;
plot(lags, acf_sq, 'k');
xlabel('Lag');
ylabel('Autocorrelation');
title('GARCH(1,1): Autocorrelation of Squared Returns');
grid on;

N = length(r);
conf = 1.96 / sqrt(N);

hold on;
yline(conf, '--', 'Color', [0.5 0.5 0.5]);
yline(-conf, '--', 'Color', [0.5 0.5 0.5]);
hold off;



























