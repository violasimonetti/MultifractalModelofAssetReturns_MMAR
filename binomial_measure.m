% Binomial Measure
clear;
clc;

% Parameters
k = 12; % Number of splits
m0 = 0.6; % Left-side weight
m1 = 1 - m0; % Right-side weight

% Initilize intervals and masses
intervals = [0, 1];
masses = 1;

% Cascade loop
for i = 1:k
    new_intervals = [];
    new_masses = [];
    for j = 1:size(intervals, 1) % for each interval j
        s = intervals(j,1);      % start point of j
        e = intervals(j,2);      % end point of j
        mid = (s + e) / 2;       % mid point of j
        mass = masses(j);        % mass to apply to j

        % randomize the selection of the mass
        r = rand;
        if rand < 0.5
            left_mass = mass * m0;
            right_mass = mass * m1;
        else
            left_mass = mass * m1;
            right_mass = mass * m0;
        end
        
        % store new intervals and masses
        new_intervals = [new_intervals; s, mid; mid, e]; % store the splittings
        new_masses = [new_masses; left_mass; right_mass]; % apply masses
    end
    intervals = new_intervals;
    masses = new_masses;
end

% Compute cdf \theta(t)
% Sort intervals by left edge to ensure correct step order
[~, idx] = sort(intervals(:,1));
intervals = intervals(idx,:);
masses = masses(idx);

%% Plot multifractal measure
x_vals = [];
y_vals = [];

for i = 1:size(intervals,1)
    a = intervals(i,1);
    b = intervals(i,2);
    m = masses(i);

    % Horizontal segment
    x_vals = [x_vals, a, b];
    y_vals = [y_vals, m, m];

    % Vertical line if not the last step
    if i < size(intervals,1)
        next_m = masses(i+1);
        x_vals = [x_vals, b, b];
        y_vals = [y_vals, m, next_m];
    end
end

figure;
plot(x_vals, y_vals, 'k');
title(['Step Function for Binomial Measure (k = ', num2str(k), ')']);
xlabel('Interval');
ylabel('Measure Density');
grid on;












