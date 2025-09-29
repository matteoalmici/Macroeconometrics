%% Macroeconometrics, Problem set 1. Matteo Almici, Juan Felipe Herrera, Dario Iori

clear all; clc; close all;

% Add path
P = genpath('C:\Users\juanf\OneDrive - Università Commerciale Luigi Bocconi\ESS\Classes\3rd semester\Macroeconometrics\Problem sets\PS1');addpath(P);
clear; 

%% Exercise 1

% Parameters
T = 500; % Number of observations
phi = 0.4; % phi coefficient
e = randn(T, 1) * sqrt(0.2); % Create a vector Tx1 of realizations from N(0,0.2)
Y = zeros(T, 1); % Initialize Y
Y(1) = e(1); % Set initial condition for Y

% For loop to generate AR(1) process
for t = 2:T
    Y(t) = phi * Y(t-1) + e(t);
end
%RA generated with filer
Y_filter = filter(1, [1 -phi], e);

% Plot both processes on the same figure
figure;

subplot(1, 2, 1); 
plot(1:T, Y, '-b', 'LineWidth', 1.5); 
hold on;
plot(1:T, Y_filter, '--r', 'LineWidth', 1.5);
hold off;

xlabel('Time');
ylabel('Value');
title('Comparison of AR(1) Processes');
legend('For-loop AR(1)', 'Filter AR(1)', 'Location', 'best');
grid on;

subplot(1, 2, 2); 
Y_IMP_REP = filter(1, [1 -phi], [1 0 0 0 0 0]);
stem(0:length(Y_IMP_REP)-1, Y_IMP_REP, 'filled'); 
title('Impulse Response Function');
xlabel('Lag');
ylabel('Response');
grid on;
set(gcf, 'Position', [100, 100, 1200, 500]);
saveas(gcf, 'Ex1_Combined.png');

sum_difference = sum(Y - Y_filter);
disp(['Sum of differences: ', num2str(sum_difference)]);
%% Exercise 2

% Parameters
T = 500; % Number of observations
T_p = 20; % Truncating from the second half of the sample onwards
phi = 0.6; % phi coefficient
mu = 3; %Mean of the process
c=mu*(1-phi);
e = randn(T+T_p, 1) * sqrt(0.4); % Generate noise
Y = zeros(T+T_p, 1); % Initialize Y
Y(1) = 20; % Starting condition

% AR(1) generating process
for t = 2:T+T_p
    Y(t) = phi * Y(t-1) + c + e(t); % Adjust for mean
end
Y_not_flawed = Y(end-T+1:end);
Y_flawed=Y(1:T_p);
figure;

subplot(1, 2, 1); 
plot(Y); hold on;
yline(3, '--r', 'Theoretical Mean', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');
title('AR(1) Process (Y)');
xlabel('Time');
ylabel('Value');
grid on;
hold off;

subplot(1, 2, 2); 
plot(Y_not_flawed); hold on;
yline(3, '--r', 'Theoretical Mean', 'LabelHorizontalAlignment', 'left', 'LabelVerticalAlignment', 'bottom');
title('AR(1) Process (Y\_not\_flawed)');
xlabel('Time');
ylabel('Value');
grid on;
hold off;

set(gcf, 'Position', [100, 100, 1200, 500]);
saveas(gcf, 'Ex2.png');

figure;

% Set figure size to be wider for better spacing
set(gcf, 'Position', [100, 100, 1200, 500]); % [left, bottom, width, height]

% First subplot: ACF of Y_not_flawed
subplot(1,2,1);
autocorr(Y_not_flawed);
title('Sample ACF Not Flawed');
[h1, p1, Qstat1, crit1] = lbqtest(Y_not_flawed, 'Lags', [5 10 15]);
xlabel('Lag');
ylabel('Sample Autocorrelation');
grid on;

% Second subplot: ACF of Y_flawed
subplot(1,2,2);
autocorr(Y_flawed);
title('Sample ACF Flawed');
[h2, p2, Qstat2, crit2] = lbqtest(Y_flawed, 'Lags', [5 10 15]);
xlabel('Lag');
ylabel('Sample Autocorrelation');
grid on;

tight_layout = @(x) set(x, 'LooseInset', get(x, 'TightInset') + [0.02, 0.02, 0.02, 0.02]);
tight_layout(gca);

saveas(gcf, 'Ex2_ACF_Comparison.png');
%we now check the estimated mean both with the trunkated and untrunkated
%data

Y_hat = sum(Y) / (T+T_p);
Y_hat_not_flawed=sum(Y_not_flawed)/T
Y_hat_flawed=sum(Y_flawed)/T_p

% Display the results in the command window
disp(['Y_hat = ', num2str(Y_hat)]);
disp(['Y_hat_not_flawed = ', num2str(Y_hat_not_flawed)]);
disp(['Y_hat_flawed = ', num2str(Y_hat_flawed)]);


%% Exercise 3

% Parameters for MA(1)
T = 500; % Number of observations
theta = 0.3; % MA coefficient
e = randn(T, 1) * sqrt(0.3); % Generate noise
Y = zeros(T, 1); % Initialize Y
Y(1) = e(1);
% For loop for MA(1)
for t = 2:T
    Y(t) = e(t) + theta * e(t-1);
end

% Using filter for MA(1)
Y_filter = filter([1 theta], 1, e);  

figure;

subplot(1, 2, 1); 
plot(1:T, Y, '-b', 'LineWidth', 1.5); 
hold on;
plot(1:T, Y_filter, '--r', 'LineWidth', 1.5);
hold off;

xlabel('Time');
ylabel('Value');
title('Comparison of MA(1) Processes');
legend('For-loop MA(1)', 'Filter MA(1)', 'Location', 'best');
grid on;

subplot(1, 2, 2); 
Y_IMP_REP = filter([1 theta],1, [1 0 0 0 0 0]);
stem(0:length(Y_IMP_REP)-1, Y_IMP_REP, 'filled'); 
title('Impulse Response Function');
xlabel('Lag');
ylabel('Response');
grid on;
set(gcf, 'Position', [100, 100, 1200, 500]);
saveas(gcf, 'Ex3_Combined.png');

sum_difference = sum(Y - Y_filter);
disp(['Sum of differences: ', num2str(sum_difference)]);

%% Exercise 4: we have generated the arma function on a separate file
%"generate_ARMA.m"

%check that it works with simple ARMA(1,1)
T=250;
sigma2=0.3;
AR=0.6;
MA=0.4;
rng("default")
[a,b] = generate_ARMA(T,sigma2,AR,MA);

%generate ARMA(1,1) as we did in point 1
phi = 0.6; theta=0.4;                                  
Yarma11 = zeros(T, 1);
Yarma11(1) = a(1);  %start from the same value so they're comparable       
% Earma11 = b;        
                 
for t = 2:T
    Yarma11(t) = phi * Yarma11(t-1)+ theta * b(t-1) + b(t);
end

%check the 2 processes are identical given the same error
diff=a-Yarma11; % Vector full of 0s, it works
sum_diff =sum(diff);
disp(['Sum of differences: ', num2str(sum_diff)]);

% plot
figure('Units', 'normalized', 'Position', [0.1 0.1 0.8 0.5]);
z = tiledlayout(1,2, 'Padding', 'compact', 'TileSpacing', 'compact');

aa1 = nexttile;
autocorr(aa1, Yarma11);
title(aa1, 'Autocorrelation Function');

aa2 = nexttile;
parcorr(aa2, Yarma11); % Plot PACF into the specified axes
title(aa2, 'Partial Autocorrelation Function'); % Add a title

% Save the figure with high resolution
set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'Ex4_P_ACF_ARMA.png', '-dpng', '-r300');
% another simple example: look if a AR(2) coincides with the PACF
AR = [0.3 0.5];
[a,b] = generate_ARMA(T,sigma2,AR,0);
figure('Units', 'normalized', 'Position', [0.1 0.1 0.8 0.5]);

z = tiledlayout(1,2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax1 = nexttile;
autocorr(ax1, a);
title(ax1, 'Autocorrelation Function');

ax2 = nexttile;
parcorr(ax2, a);
title(ax2, 'Partial Autocorrelation Function');
set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'Ex4_P_ACF_AR.png', '-dpng', '-r300');

% now we create a MA(2) for the same purpose
MA = [0.4 0.6];
[a,b] = generate_ARMA(T,sigma2,0,MA);
figure('Units', 'normalized', 'Position', [0.1 0.1 0.85 0.5]);

z = tiledlayout(1,2, 'Padding', 'compact', 'TileSpacing', 'compact');

% First plot: Autocorrelation Function
ax1 = nexttile;
autocorr(ax1, a); % Plot ACF into the specified axes
title(ax1, 'Autocorrelation Function'); % Add a title

% Second plot: Partial Autocorrelation Function
ax2 = nexttile;
parcorr(ax2, a); % Plot PACF into the specified axes
title(ax2, 'Partial Autocorrelation Function'); % Add a title

% Save the figure with high resolution
set(gcf, 'PaperPositionMode', 'auto');
print(gcf, 'Ex4_P_ACF_MA.png', '-dpng', '-r300');
%% Exercise 5: Compute the empirical distributions of the OLS estimator in the case of
% an AR(1) with phi = 0.4 and T = 250 (you are free to choose the variance of the
% innovation).
clear all; close all;
%generate AR(1) with our function 
rng("default")
phi_true = 0.4;
[a,b] = generate_ARMA(250,0.3,phi_true,0);

%compute empirical distribution 
phi=0.4;
phi_null = 0;
sigma = sqrt(0.3);   
T = 200;
simu = 10000;
beta = zeros(simu,1);
test = zeros(simu,1);
for j = 1:simu
    e = sigma * randn(T, 1);
    Y = zeros(T, 1);
    X = zeros(T, 1);    
    for t = 2:T
        Y(t) = phi * Y(t-1) + e(t);
        X(t) = Y(t-1);
    end    
    % Estimate OLS beta using regression function
    [beta(j), res_a, cov(j)] = regression_luca(Y, X);
    %[ ~, ~ , cov(j)] = regression_luca(Y, X);
    test(j)=(beta(j)-phi_null)/(sqrt(cov(j))); % It should be the coeff = .4
end


percentage_rejection = sum(abs(test)>1.96)/simu;

%histogram of beta
histogram(beta,40,'Normalization','pdf'); 
xlabel('OLS Estimate of \phi');
ylabel('Frequency');
% title('Histogram of OLS Estimates');
hold on;
 % Plot true value line
y_limits = ylim;
plot([phi_true phi_true], y_limits, 'r--', 'LineWidth', 2);
hold off;
% title(['T = ', num2str()]);
xlabel('$\hat{\phi}$', 'Interpreter', 'latex');
ylabel('Density');
sgtitle('Empirical Distribution of $\hat{\phi}$ with $\phi=0.4$' , 'Interpreter', 'latex');
saveas(gcf, 'Ex5.png');

%histogram of beta for phi = 0 true value
% t value for true phi
test_true=1.972;
histogram(test,40,'Normalization','pdf'); 
xlabel('t-statistic');
ylabel('Frequency');
% title('Histogram of OLS Estimates');
hold on;
 % Plot true value line
y_limits = ylim;
plot([test_true test_true], y_limits, 'r--', 'LineWidth', 2);
hold off;
% title(['T = ', num2str()]);
xlabel('$\hat{\phi}$', 'Interpreter', 'latex');
ylabel('Density');
sgtitle('Empirical Distribution of $t-statistic$' , 'Interpreter', 'latex');
saveas(gcf, 'Ex5b.png');
%% Exercise 6
% Clear workspace and set random seed for reproducibility
clear; close all; clc;
rng(1); % Set seed for reproducibility

% Parameters
phi_true = 0.9;           % True parameter value
T_values = [50, 100, 200, 1000]; % Different sample sizes
Nsim = 10000;              % Number of simulations per sample size

% Preallocate cell array to store estimates
phi_hat = cell(length(T_values),1);

% Loop over different sample sizes
for idx = 1:length(T_values)
    T = T_values(idx);
    phi_estimates = zeros(Nsim,1);
    
    % Simulation loop
    for sim = 1:Nsim
        % Generate white noise errors
        e = randn(T,1);
        
        % Initialize AR(1) process
        y = zeros(T,1);
        %y(1) = e(1)/(1 - phi_true); % Start at stationary distribution
        X = zeros(T, 1);
        y(1) = e(1); % First period should be the WN only since there is no yt-1
        % Simulate AR(1) process
        for t = 2:T
            y(t) = phi_true * y(t-1) + e(t);
            X(t) = y(t-1);
        end
        
        % OLS Estimation
        %y_lag = y(1:end-1);
        %y_current = y(2:end);
        phi_hat_sim = X\y;
        phi_estimates(sim) = phi_hat_sim;
    end
    
    % Store estimates
    phi_hat{idx} = phi_estimates;
end

% Plotting histograms of the OLS estimates
figure;
for idx = 1:length(T_values)
    subplot(2,2,idx);
    histogram(phi_hat{idx},50,'Normalization','percentage');ylim([0,10]) % 50 bins, normalized
    hold on;
    % Plot true value line
    y_limits = ylim;
    plot([phi_true phi_true], y_limits, 'r--', 'LineWidth', 2);
    hold off;
    title(['T = ', num2str(T_values(idx))]);
    xlabel('$\hat{\phi}$', 'Interpreter', 'latex');
    ylabel('Density');
    xlim([0.7 1]); % Adjust x-axis limits for better visualization
end
sgtitle('Empirical Distribution of $\hat{\phi}$ for Different Sample Sizes', 'Interpreter', 'latex');
saveas(gcf, 'Ex6.png');
%% Exercise 7

clear; close all; clc;
theta = 0.6;
T = 250;        % Sample size
nSim = 5000;    % Number of simulations

a_est = zeros(nSim, 1);

for sim = 1:nSim

    % Generate white noise
    epsilon = randn(T+1, 1);  % T+1 to account for lag
    
    % Initialize x_t
    x = zeros(T+1, 1);
    x(1) = epsilon(1); % Since in t=1 x=e;
    % Generate MA(1) process
    for t = 2:T+1
        x(t) = epsilon(t) + theta * epsilon(t-1);
    end
    
    % Prepare data for regression
    x_t = x(2:end);
    x_t1 = x(1:end-1);
    
    % Regress x_t on x_{t-1}
    X = [ones(T, 1), x_t1];  % Including intercept
    beta = X \ x_t;
    
    % Store the slope coefficient (estimate of 'a')
    a_est(sim) = beta(2);
end

% Mean of the OLS estimates
mean_a = mean(a_est);

% Variance of the OLS estimates
var_a = var(a_est);

% Display results
fprintf('Mean of OLS estimates: %f\n', mean_a);
fprintf('Variance of OLS estimates: %f\n', var_a);



%What happens when we increase sample size? We repeat the same process for
%different values of T

T_values = [500, 1000, 10000];
mean_a_T = zeros(length(T_values), 1);
var_a_T = zeros(length(T_values), 1);
est = cell(length(T_values),1);

for idx = 1:length(T_values)
    T = T_values(idx);
    a_estimates = zeros(nSim, 1);
    
    for sim = 1:nSim
        % Generate white noise
        epsilon = randn(T+1, 1);
        
        % Initialize x_t
        x = zeros(T+1, 1);
        
        % Generate MA(1) process
        for t = 2:T+1
            x(t) = epsilon(t) + theta * epsilon(t-1);
        end
        
        % Prepare data for regression
        x_t = x(2:end);
        x_t1 = x(1:end-1);
        
        % Regress x_t on x_{t-1}
        X = [ones(T, 1), x_t1];
        beta = X \ x_t;
        
        % Store the slope coefficient
        a_estimates(sim) = beta(2);
    end
    
    % Compute mean and variance
    mean_a_T(idx) = mean(a_estimates);
    var_a_T(idx) = var(a_estimates);
    %Store estimates
    est{idx}=a_estimates;
end
a_true = theta/(1+theta^2);

% Plot histograms
figure;
subplot(2,2,1)
histogram(a_est,50, 'Normalization', 'percentage');xlim([0.25, 0.6]);ylim([0, 6.5])
hold on;
% Plot true value line
y_limits = ylim;
plot([a_true a_true], y_limits, 'r--', 'LineWidth', 2);
hold off;
xlabel('OLS Estimate of a');
ylabel('Probability Density');
title('Empirical Distribution of OLS Estimator (T = 250)');
for idx = 1:length(T_values)
    subplot(2,2,idx+1);
    histogram(est{idx},50,'Normalization','percentage');xlim([0.25, 0.6]);ylim([0,6.5]); % 50 bins, normalized 
    hold on;
    % Plot true value line
    y_limits = ylim;
    plot([a_true a_true], y_limits, 'r--', 'LineWidth', 2);
    hold off;
    xlabel('$\hat{a}$', 'Interpreter', 'latex')
    ylabel('Density');
    title(['T = ', num2str(T_values(idx))]);
end
sgtitle('Empirical Distribution of $\hat{a}$ for Different Sample Sizes', 'Interpreter', 'latex');
saveas(gcf, 'Ex7.png');
% Display mean and variance for different T
disp(table(T_values', mean_a_T, var_a_T, 'VariableNames', {'T', 'Mean_OLS', 'Variance_OLS'}));
