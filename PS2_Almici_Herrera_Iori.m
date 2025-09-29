%% Macroeconometrics, Problem set 2. Matteo Almici, Juan Felipe Herrera, Dario Iori

clear all; clc; close all;

% Add path
P = genpath('C:\Users\juanf\OneDrive - Università Commerciale Luigi Bocconi\ESS\Classes\3rd semester\Macroeconometrics\Problem sets\PS2');addpath(P);
clear; 


%%%%%%%%%%%%%%
% Exercise 1
%%%%%%%%%%%%%%
% Parameters
phi = 1;
T = 250;
num_simulations = 1000; % Number of simulations to estimate empirical distribution
sigma_epsilon = 1; % Variance of the error term
beta_estimates = zeros(num_simulations, 1); % Store OLS estimates

% Simulation
for i = 1:num_simulations
    y = zeros(T, 1);
    epsilon = sigma_epsilon * randn(T, 1); % Random noise

    % Generate AR(1) process
    for t = 2:T
        y(t) = phi * y(t-1) + epsilon(t);
    end

    % Estimate phi using OLS
    X = y(1:end-1);
    Y = y(2:end);
    beta_estimates(i) = (X' * X) \ (X' * Y); % OLS estimator
end

% Plot histogram of OLS estimates
figure;
histogram(beta_estimates, 'Normalization', 'pdf');
title('Empirical Distribution of OLS Estimator for AR(1)');
xlabel('OLS Estimate');
ylabel('Density');
saveas(gcf, 'Ex1_a.png');
%% Part b-c
clear all; close all;
phi = 1;
T = 250;
% constant in the test regression
rng("default");
Simul = 1000;
for t = 1:Simul
    e = randn(T,1);
    y = filter(1,[1 -phi],e);                           
    X = [ones(T-1,1) y(1:end-1,1)];                     
    Y = y(2:end,1)-y(1:end-1,1);                        
    XX_inv = inv(X'*X);
    rho_hat(:,t) = X\Y;                                   % OLS 
    sig_hat(t) = cov(Y - X*rho_hat(:,t));                 
    var_rho = XX_inv(2,2)*sig_hat(t);                       
    t_ratio(t) = (rho_hat(2,t) - (phi-1))/sqrt(var_rho);   % t-statistic
end

% under Normality
rej = sum(t_ratio>-1.64)/Simul;% one-sided, 5%
disp(rej)

figure;
subplot(1,2,1);hist(rho_hat(2,:),30);title('histogram of $\hat{\rho}$','Interpreter','Latex');
subplot(1,2,2);hist(t_ratio,30);title('histogram of t-ratio','Interpreter','Latex');
prctile(t_ratio,[1 5 10])
disp('----')
true_ones = [-3.46 -2.88 -2.57]; 
disp(true_ones)
saveas(gcf, 'Ex1_b.png');
figure
histogram(rho_hat(2,:),30,'FaceColor','b');title('$\hat{\phi}$ Histogram','Interpreter','Latex');
% saveas(gcf, 'Ex1_c.png');
figure
histogram(t_ratio,30,'FaceColor','b');title('t-stat Histogram: DF (blue) - N(0,1) (red)','Interpreter','Latex');hold on
histogram(randn(Simul,1),30,'FaceColor','r');hold off
saveas(gcf, 'Ex1_c.png');
%% 
% part d-e
clear all

phi = 1;
T = 250;
Simul = 1000;
delta = 0.5;

% Parameters for F-test
n_restr = 1; % Number of restrictions for chi-squared
critical_value = chi2inv(0.95, n_restr); % Critical value at 95% confidence
reject_count = 0; % Counter for rejections
F_test = zeros(Simul, 1); % Store F-test statistics

rng("default");
for t = 1:Simul
    e = randn(T,1);
    y = filter(1,[1 -phi],e + delta); % random walk with drift
    X = [ones(T-1,1) (1:T-1)' y(1:end-1,1)];% with constant
    Y = y(2:end,1)-y(1:end-1,1);
    XX_inv = inv(X'*X);
    rho_hat(:,t) = X\Y;
    sig_hat(t) = (Y - X*rho_hat(:,t))'*(Y - X*rho_hat(:,t))/(T-1-3);
    var_rho = XX_inv(3,3)*sig_hat(t);
    R = [0 1 0;0 0 1];
    q = [0 0]';
    n_restr = 2;
    T1 = (R*rho_hat(:,t)-q);
    F_test(t) = T1'*inv(sig_hat(t)*R*XX_inv*R')*T1/n_restr;

    % Check if F-test statistic exceeds critical value
    if F_test(t) > critical_value
        reject_count = reject_count + 1;
    end
end
% Calculate rejection rate
rejection_rate = reject_count / Simul;
disp(['Rejection rate at 95% confidence level: ', num2str(rejection_rate)]);

figure;
subplot(2,1,1);hist(rho_hat(3,:),30);title('$\hat{\rho}$ Histogram','Interpreter','Latex');
subplot(2,1,2);hist(F_test,30);title('F-test Histogram');
saveas(gcf, 'Ex1_d.png');
disp('under chi2')
disp('      .9     .95     .99')
[sum(F_test>chi2inv(.90,3)) sum(F_test>chi2inv(.95,3)) sum(F_test>chi2inv(.99,3))]/Simul
prctile(F_test,[90 95 99])
true_values = [5.39 6.34 8.43];
disp(true_values)

% part f
clear all

phi = 1;
T = 250;
delta = 0.1; % This is a trend growth rate since we are doing differences
alpha = .2;
Simul = 1000;
rng("default")
for t = 1:Simul
    e = randn(T,1);
    for s = 1:T
        y(s,1) = alpha + delta*s + e(s);
    end
    X = [ones(T-1,1) (1:T-1)' y(1:end-1,1)];
    Y = y(2:end,1)-y(1:end-1,1);
    XX_inv = inv(X'*X);
    rho_hat(:,t) = X\Y;
    sig_hat(t) = cov(Y - X*rho_hat(:,t));
    s_rho = XX_inv(3,3)*sig_hat(t);
    R = [0 1 0;0 0 1];
    q = [0 0]';
    n_restr = 2;
    T1 = (R*rho_hat(:,t)-q);
    F_test(t) = T1'*inv(sig_hat(t)*R*XX_inv*R')*T1/n_restr;
end

rej = sum(F_test>6.34)/Simul; % 5% test: rejecting
disp(['Rejection rate at 95% confidence level: ', num2str(rej)])
figure
hist(rho_hat(3,:),30)
saveas(gcf, 'Ex1_f.png');

%% Deterministic time trend + AR (phi=0.6)

clear all

phi = .6;
T = 250;
delta = 0.1; % This is a trend growth rate since we are doing differences
alpha = .2;
Simul = 1000;
for t = 1:Simul
    e = randn(T,1);
    y(1) = 0;
    for s = 2:T+1
        y(s,1) = alpha + delta*(s-1) + phi*y(s-1,1) + e(s-1);
    end
    y = y(2:end,1);
    X = [ones(T-1,1) (1:T-1)' y(1:end-1,1)];
    Y = y(2:end,1)-y(1:end-1,1);
    XX_inv = inv(X'*X);
    rho_hat(:,t) = X\Y;
    sig_hat(t) = cov(Y - X*rho_hat(:,t));
    s_rho = XX_inv(3,3)*sig_hat(t);
    R = [0 1 0;0 0 1];
    q = [0 0]';
    n_restr = 2;
    T1 = (R*rho_hat(:,t)-q);
    F_test(t) = T1'*inv(sig_hat(t)*R*XX_inv*R')*T1/n_restr;
end

rej = sum(F_test>6.34)/Simul; % 5% test: rejecting 100%

%%%%%%%%%%%%%%
% Exercise 2 
%%%%%%%%%%%%%%

rng(34587)

MC = 5000; % Monte Carlo sample
T = 500; %  number of realizations of y and z
sigma_y = 0.1; % variance on y
sigma_z = 0.1; % variance on z
sigma_mu = 0.5; % variance of mu
critical_value = 1.96; %t-test critical value (alpha=0.05)

sd_y = sqrt(sigma_y);
sd_z = sqrt(sigma_z);
sd_mu = sqrt(sigma_mu);
%% CASE I: both {y} and {z} are stationary ; the classical regression model is appropriate

% Initialize the variables we will store throughout the MC simulations
beta = zeros(MC,1);
sd_beta = zeros(MC,1);
t_stat = zeros(MC,1);
R2 = zeros(MC,1);

for j = 1:MC
    e_y = sd_y * randn(T, 1);
    e_z = sd_z * randn(T, 1);
    phi_Y = 0.2; %y and z autoregressive parameters (both satisfy the condition for stationarity)
    phi_Z = 0.5;
    alpha = 0; % drift in {y}
    gamma = 0; % drift in {z}
    
    Y = zeros(T, 1); 
    Z = zeros(T, 1); 

    Y(1) = e_y(1); % initiating the sequence of ys
    Z(1) = e_z(1); % initiating the sequence of zs
    
    % DGP for both {y} and {z}
    for t = 2:T
        Y(t) = alpha + phi_Y * Y(t-1) + e_y(t);
        Z(t) = gamma + phi_Z * Z(t-1) + e_z(t);
    end
    %clearly {y} and {z} are completely unrelated 
   
    X = [ones(T,1) Z]; % regressors
    % Carry out OLS regression: Y_t = a + b * Z_t + error
    beta_vec=X\Y;
    residuals = Y - X*beta_vec; %regression residuals
    cov_b = inv(X'*X)*cov(residuals);%OLS VARCOV matrix
    
    % Extract beta and its sd dev
    beta(j) = beta_vec(2); % Coefficient on Z (X)
    sd_beta(j) = sqrt(cov_b(2,2));
    
    % Compute the the t-statistic for H_0: beta=0
    t_stat(j) = beta(j) / sd_beta(j);
    
    % Compute the R-squared for the estimated model
    SSR = sum(residuals.^2);
    SST = sum((Y - mean(Y)).^2);
    R2(j) = 1 - SSR / SST;
end


mdl = fitlm(Z, Y); %regress {y} onto {z}

% Generate values for plotting the fitted line
Z_plot = linspace(min(Z), max(Z), 500)'; % select 100 point between min(Z) and max(Z) to construct the regression line based on fitlm 
Y_pred = predict(mdl, Z_plot); %regression line 

figure(1);
subplot(2,2,3);plot(residuals);title('CASE I: Residuals') %stationary residuals
hold on

subplot(2,2,1);plot(Z);title('z') % stationary
hold on

subplot(2,2,2);plot(Y);title('y') % stationary
hold on

% Plot regression of Y on Z on the subplot
subplot(2,2,4);
plot(Z, Y, 'o'); 
hold on;
plot(Z_plot, Y_pred, '-r', 'LineWidth', 2); % Fitted regression line
title('CASE I: Linear regression of Y on Z');
xlabel('z');
ylabel('y');
xlim([-1,1]);
ylim([-1.5,1.5])
hold off;


% Montecarlo simulation distributions

sum(abs(t_stat)>critical_value)/MC

figure(2)

subplot(3,1,1);histogram(beta);title('Case I: Distribution of the regression coefficient b')
hold on

subplot(3,1,2);histogram(t_stat);title('Case I: Distribution of the t-stat')
hold on

subplot(3,1,3);ksdensity(R2);title('Case I: Distribution of the R-squared')
hold on

close all
%% CASE II : {y} and {z} are integrated of different orders ; the classical regression model is meaningless

rng(34587)


beta = zeros(MC,1);
sd_beta = zeros(MC,1);
t_stat = zeros(MC,1);
R2 = zeros(MC,1);


for j = 1:MC
    e_y = sd_y * randn(T, 1);
    e_z = sd_z * randn(T, 1);
    phi_Y = 1; %y and z autoregressive parameters (now {y} is an I(1) and {z} is an I(0))
    phi_Z = 0.6;
    alpha = 0; % drift in {y}
    gamma = 0; % drift in {z}
    
    Y = zeros(T, 1); 
    Z = zeros(T, 1); 

    Y(1) = e_y(1); % initiating the sequence of ys
    Z(1) = e_z(1); % initiating the sequence of zs
    
    % DGP for both {y} and {z}
    for t = 2:T
        Y(t) = alpha + phi_Y * Y(t-1) + e_y(t);
        Z(t) = gamma + phi_Z * Z(t-1) + e_z(t);
    end
    %clearly {y} and {z} are completely unrelated 
   
    X = [ones(t,1) Z]; % regressors
    % Carry out OLS regression: Y_t = a + b * Z_t + error
    beta_vec=X\Y;
    residuals = Y - X*beta_vec; %regression residuals
    cov_b = inv(X'*X)*cov(residuals);%OLS VARCOV matrix
    
    % Extract beta and its sd dev
    beta(j) = beta_vec(2); % Coefficient on Z (X)
    sd_beta(j) = sqrt(cov_b(2,2));
    
    % Compute the the t-statistic for H_0: beta=0
    t_stat(j) = beta(j) / sd_beta(j);
    
    % Compute the R-squared for the estimated model
    SSR = sum(residuals.^2);
    SST = sum((Y - mean(Y)).^2);
    R2(j) = 1 - SSR / SST;
end


mdl = fitlm(Z, Y); %regress {y} onto {z}

% Generate values for plotting the fitted line
Z_plot = linspace(min(Z), max(Z), 500)'; % select 100 point between min(Z) and max(Z) to construct the regression line based on fitlm 
Y_pred = predict(mdl, Z_plot); %regression line 

figure(1);
subplot(2,2,3);plot(residuals);title('CASE II: Residuals') %stationary residuals
hold on

subplot(2,2,1);plot(Z);title('z') % stationary
hold on

subplot(2,2,2);plot(Y);title('y') % stationary
hold on

% Plot regression of Y on Z on the subplot
subplot(2,2,4);
plot(Z, Y, 'o'); 
hold on;
plot(Z_plot, Y_pred, '-r', 'LineWidth', 2); % Fitted regression line
title('CASE II: Linear regression of Y on Z');
xlabel('z');
ylabel('y');
xlim([-1,1]);
ylim([-7,5]);
hold off;


% Montecarlo simulation distributions

sum(abs(t_stat)>critical_value)/MC

figure(2)

subplot(3,1,1);histogram(beta);title('Case II: Distribution of the regression coefficient b')
hold on

subplot(3,1,2);histogram(t_stat);title('Case II: Distribution of the t-stat')
hold on

subplot(3,1,3);ksdensity(R2);title('Case II: Distribution of the R-squared')
hold on

close all
%% CASE III: non-stationary {y} and {z} are integrated of the same order and the residual sequence contains a stochasti trend; spurous regression

rng(304587)

beta = zeros(MC,1);
sd_beta = zeros(MC,1);
t_stat = zeros(MC,1);
R2 = zeros(MC,1);


for j = 1:MC
    e_y = sd_y * randn(T, 1);
    e_z = sd_z * randn(T, 1);
    phi_Y = 1; %y and z autoregressive parameters (now {y}, {z} are I(1))
    phi_Z = 1;
    alpha = 0.2; % drift in {y}
    gamma = -0.1; % drift in {z}
    
    Y = zeros(T, 1); %initiatin sequence of y's
    Z = zeros(T, 1); %initiatin sequence of z's
    
    % DGP for both {y} and {z}
    for t = 2:T
        Y(t) = alpha + phi_Y * Y(t-1) + e_y(t);
        Z(t) = gamma + phi_Z * Z(t-1) + e_z(t);
    end
    %clearly {y} and {z} are completely unrelated 
   
    X = [ones(T,1) Z]; % regressors
    % Carry out OLS regression: Y_t = a + b * Z_t + error
    beta_vec=X\Y;
    residuals = Y - X*beta_vec; %regression residuals
    cov_b = inv(X'*X)*cov(residuals);%OLS VARCOV matrix
    
    % Extract beta and its sd dev
    beta(j) = beta_vec(2); % Coefficient on Z (X)
    sd_beta(j) = sqrt(cov_b(2,2));
    
    % Compute the the t-statistic for H_0: beta=0
    t_stat(j) = beta(j) / sd_beta(j);
    
    % Compute the R-squared for the estimated model
    SSR = sum(residuals.^2);
    SST = sum((Y - mean(Y)).^2);
    R2(j) = 1 - SSR / SST;
end


mdl = fitlm(Z, Y); %regress {y} onto {z}

% Generate values for plotting the fitted line
Z_plot = linspace(min(Z), max(Z), 500)'; % select 100 point between min(Z) and max(Z) to construct the regression line based on fitlm 
Y_pred = predict(mdl, Z_plot); %regression line 

figure(1);
subplot(2,2,3);plot(residuals);title('CASE III: Residuals') %stationary residuals
hold on

subplot(2,2,1);plot(Z);title('z') % stationary
hold on

subplot(2,2,2);plot(Y);title('y') % stationary
hold on

% Plot regression of Y on Z on the subplot
subplot(2,2,4);
plot(Z, Y, 'o'); 
hold on;
plot(Z_plot, Y_pred, '-r', 'LineWidth', 2); % Fitted regression line
title('CASE III: Linear regression of Y on Z');
xlabel('z');
ylabel('y');
xlim([-20,0]);
ylim([-5,60]);
hold off;


% Montecarlo simulation distributions

sum(abs(t_stat)>critical_value)/MC

figure(2)

subplot(3,1,1);histogram(beta);title('Case III: Distribution of the regression coefficient b')
hold on

subplot(3,1,2);histogram(t_stat);title('Case III: Distribution of the t-stat')
hold on

subplot(3,1,3);ksdensity(R2);title('Case III: Distribution of the R-squared')
hold on

mean(beta)
mean(R2)

close all
%% CASE IV: non-stationary {y} and {z} are integrated of the same order and the residual sequence is stationary; {y} and {z} are cointegrated.

rng(304587)

beta = zeros(MC,1);
sd_beta = zeros(MC,1);
t_stat = zeros(MC,1);
R2 = zeros(MC,1);


for j = 1:MC
    e_y = sd_y * randn(T, 1);
    e_z = sd_z * randn(T, 1);
    e_mu = sd_mu * randn(T, 1);
    phi_Y = 1; %y and z autoregressive parameters (now {y}, {z} are I(1))
    phi_Z = 1;
    phi_mu = 1; %random walk 
    alpha = 0.2; % drift in {y}
    gamma = -0.1; % drift in {z}
    
    Y = zeros(T, 1); 
    Z = zeros(T, 1); 
    mu = zeros(T, 1);

    mu(1) = e_mu(1); % initiating the sequence of mus
 
    Y(1) = mu(1) + e_y(1); % initiating the sequence of ys
    z(1) = mu(1) + e_z(1); % initiating the sequence of zs

    for t=2:T
        mu(t)= phi_mu*mu(t-1) + e_mu(t); %we pre-emptively run a random walk {mu} 
    end 
    
    % DGP for both {y} and {z}
    for t = 2:T
        Y(t) = alpha + mu(t) + e_y(t);
        Z(t) = gamma + mu(t) + e_z(t);
    end
    %clearly {y} and {z} are cointegrated
   
    X = [ones(T,1) Z]; % regressors
    % Carry out OLS regression: Y_t = a + b * Z_t + error
    beta_vec=X\Y;
    residuals = Y - X*beta_vec; %regression residuals
    cov_b = inv(X'*X)*cov(residuals);%OLS VARCOV matrix
    
    % Extract beta and its sd dev
    beta(j) = beta_vec(2); % Coefficient on Z (X)
    sd_beta(j) = sqrt(cov_b(2,2));
    
    % Compute the the t-statistic for H_0: beta=0
    t_stat(j) = beta(j) / sd_beta(j);
    
    % Compute the R-squared for the estimated model
    SSR = sum(residuals.^2);
    SST = sum((Y - mean(Y)).^2);
    R2(j) = 1 - SSR / SST;
end


mdl = fitlm(Z, Y); %regress {y} onto {z}

% Generate values for plotting the fitted line
Z_plot = linspace(min(Z), max(Z), 500)'; % select 100 point between min(Z) and max(Z) to construct the regression line based on fitlm 
Y_pred = predict(mdl, Z_plot); %regression line 

figure(1);
subplot(2,2,3);plot(residuals);title('CASE IV: Residuals') %stationary residuals
hold on

subplot(2,2,1);plot(Z);title('z') % stationary
hold on

subplot(2,2,2);plot(Y);title('y') % stationary
hold on

% Plot regression of Y on Z on the subplot
subplot(2,2,4);
plot(Z, Y, 'o'); 
hold on;
plot(Z_plot, Y_pred, '-r', 'LineWidth', 2); % Fitted regression line
title('CASE IV: Linear regression of Y on Z');
xlabel('z');
ylabel('y');
xlim([-20,4]);
ylim([-20,5]);
hold off;


% Montecarlo simulation distributions

sum(abs(t_stat)>critical_value)/MC

figure(2)

subplot(3,1,1);histogram(beta);title('Case IV: Distribution of the regression coefficient b')
hold on

subplot(3,1,2);histogram(t_stat);title('Case IV: Distribution of the t-stat')
hold on

subplot(3,1,3);ksdensity(R2);title('Case IV: Distribution of the R-squared')
hold on

mean(beta)
mean(R2)

%%
%%%%%%%%%%%%%%
% Exercise 3 
%%%%%%%%%%%%%%

clear 
close all
rng(2)
%Load data
data = xlsread("Romer_Romer.xlsx");  

%Assign variables
inflation = data(:,1);
unemployment = data(:,2);
ffr = data(:,3);
Romer_shocks = data(:,4);

%VAR model specification using varm (4 variables, 4 lags)
numseries1 = 4;
p = 4;
mod1 = varm(numseries1,p);
mod1.SeriesNames = ["Inflation" "Unemployment" "ffr" "Romer_Romer_Shock"];
%VAR estimation with estimate()
mod1_est = estimate(mod1, data);
summarize(mod1_est)
%Granger causality test with gctest
h1 = gctest(mod1_est);

% Display the results
disp('Granger Causality Test Results:');
testDescriptions = {
    'Unemployment causing Inflation'
    'FFR causing Inflation'
    'RomerShocks causing Inflation'
    'Inflation causing Unemployment'
    'FFR causing Unemployment'
    'RomerShocks causing Unemployment'
    'Inflation causing FFR'
    'Unemployment causing FFR'
    'RomerShocks causing FFR'
    'Inflation causing RomerShocks'
    'Unemployment causing RomerShocks'
    'FFR causing RomerShocks'
};
% Loop through h and interpret results
for k = 1:length(h1)
    if h1(k) == 1
        fprintf('Reject H0: %s (Granger causality exists)\n', testDescriptions{k});
    else
        fprintf('Cannot reject H0: %s (No Granger causality)\n', testDescriptions{k});
    end
end


% Now we estimate the model removing series for ffr
data(:,3)=[];

numseries2 = 3;
p = 4;
mod2 = varm(numseries2,p);
mod2.SeriesNames = ["Inflation" "Unemployment" "Romer_Romer_Shock"];

mod2_est = estimate(mod2, data);
summarize(mod2_est)
h2=gctest(mod2_est);
% Display the results
disp('Granger Causality Test Results (Model without FFR):');
testDescriptions2 = {
    'Unemployment causing Inflation'
    'RomerShocks causing Inflation'
    'Inflation causing Unemployment'
    'RomerShocks causing Unemployment'
    'Inflation causing RomerShocks'
    'Unemployment causing RomerShocks'
};

% Loop through h2 and interpret results
for k = 1:length(h2)
    if h2(k) == 1
        fprintf('Reject H0: %s (Granger causality exists)\n', testDescriptions2{k});
    else
        fprintf('Cannot reject H0: %s (No Granger causality)\n', testDescriptions2{k});
    end
end

% Interpretation:
% At the 5% significance level, if we reject the null hypothesis, it means that the past values
% of the causing variable provide statistically significant information about the future values
% of the affected variable, beyond what is contained in its own past values.

%%
%%%%%%%%%%%%%%
% Exercise 4
%%%%%%%%%%%%%%
clear
rng(34587)


beta = 0.6;
T = 500;   % Number of observations
MC = 5000;   % Number of simulations
IRF_lags = 5;

% Estimated IRF Matrices
IRF_eta_x = zeros(MC, IRF_lags);
IRF_eta_y= zeros(MC, IRF_lags);
IRF_epsilon_x = zeros(MC, IRF_lags);
IRF_epsilon_y = zeros(MC, IRF_lags);


% Shock covariance matrix
var_eta = 1; % variance on eta
var_epsilon = 0.8; % variance on epsilon
sd_eta = sqrt(var_eta);
sd_epsilon = sqrt(var_epsilon); 

H = [1 1 ; beta/(1-beta) (beta^2)/(1-beta) + beta];
det(H)== 0;%check for the det(H(1)) for invertibility
% Loop for simulations
for s = 1:MC
    % Step 1: Generate the data according to the DGP
    % Multivariate normal random numbers: uncorrelated shocks; mean= [0 0], var_cov ; dimension T
    x = zeros(T,1);
    y = zeros(T,1);

    eta = sd_eta*randn(T,1); % etas
    epsilon = sd_epsilon*randn(T,1); % epsilons
    
    x(1) = eta(1); % initiating the sequence of xs
    x(2) = eta(2);

    y(1) = (beta/(1-beta))*eta(1)+(beta^2/(1-beta))*epsilon(1); % initiating the sequence of ys
    y(2) = (beta/(1-beta))*eta(2)+(beta^2/(1-beta))*epsilon(2)+beta*epsilon(1);
    
    for t = 3:T % generating observations from the the DGP
        x(t) = eta(t)+epsilon(t-2);
        y(t) = (beta/(1-beta))*eta(t)+(beta^2/(1-beta))*epsilon(t)+beta*epsilon(t-1); 
    end

    %we now estimate the VAR using ols
    %we before set up the data to be used to estimate it

    X_ind=x(5:end);
    X_reg=[x(4:end-1) ,y(4:end-1) ,x(3:end-2) ,y(3:end-2) ,x(2:end-3) ,y(2:end-3) ,x(1:end-4) ,y(1:end-4)];

    a_coeff=X_reg\X_ind; %we estimate the first VAR eq using OLS

    Y_ind=y(5:end);
    Y_reg=[x(5:end) ,x(4:end-1) ,y(4:end-1) ,x(3:end-2) ,y(3:end-2) ,x(2:end-3) ,y(2:end-3) ,x(1:end-4) ,y(1:end-4)];
    %NB in the y regressors we include the contemporaneous effect of x on y
    %according to the DGP

    b_coeff=Y_reg\Y_ind; %we estimate the second VAR eq using OLS

    %by our own calculations we are able to retrieve the structural matrix
    %A that will be used to estimate the IRF and correct fort he
    %contemporaneous effect of x on y

    A = [1 0 ; - b_coeff(1) 1]; %structural matrix
    G = inv(A); %we compute the inverse of A (which is equal to the CH decoposition of the VCOV matrix of the errors in the reduced form

    %we now assemble the matrices W_i that are the matrices of the
    %companion form of the VAR(4) containing the estimated coefficinets for
    %the various lags of [x_t y_t] 

    W_1 = G*[a_coeff(1) a_coeff(2) ; b_coeff(2) b_coeff(3)];
    W_2 = G*[a_coeff(3) a_coeff(4) ; b_coeff(4) b_coeff(5)];
    W_3 = G*[a_coeff(5) a_coeff(6) ; b_coeff(6) b_coeff(7)];
    W_4 = G*[a_coeff(7) a_coeff(8) ; b_coeff(8) b_coeff(9)];

    % we now asseble matrix W; the companion matrix

    W = [W_1 W_2 W_3 W_4 ; ones(2,2) zeros(2,6) ; zeros(2,2) ones(2,2) zeros(2,4); zeros(2,4) ,ones(2,2) ,zeros(2,2)];

    %then we assemble the marix U where we store the Cholsesky facor G

    U = [G; zeros(2,2); zeros(2,2); zeros(2,2)];

    %we are now ready to compute the IRF
    %notice that IRF_(t+k)= W^k*U

    IRF_1 = (W^1)*U;
    IRF_2 = (W^2)*U;
    IRF_3 = (W^3)*U;
    IRF_4 = (W^4)*U;

    % Impulse response function
    
    irf_0 = [U(1,:), U(2,:)];
    irf_1 = [IRF_1(1,:) IRF_1(2,:)];
    irf_2 = [IRF_2(1,:) IRF_2(2,:)];
    irf_3 = [IRF_3(1,:) IRF_3(2,:)];
    irf_4 = [IRF_4(1,:) IRF_4(2,:)];

    irf=[irf_0; irf_1; irf_2; irf_3; irf_4];

    IRF_eta_x(s,:) = irf(:,1)';
    IRF_eta_y(s,:) = irf(:,3)';
    IRF_epsilon_x(s,:) = irf(:,2)';
    IRF_epsilon_y(s,:) = irf(:,4)';
   
end 

%theoretical IRFs
IRF_theoretical_eta_x = [1, 0, 0, 0, 0];
IRF_theoretical_eta_y = [beta/(1-beta), 0, 0, 0, 0];
IRF_theoretical_epsilon_x = [0, 0, 1, 0, 0];
IRF_theoretical_epsilon_y = [beta^2/(1-beta), beta, 0, 0, 0];

%emprirical IRFs computed as a mean across MC simulations

IRF_emp_eta_x = mean(IRF_eta_x,1);
IRF_emp_eta_y = mean(IRF_eta_y,1);
IRF_emp_epsilon_x = mean(IRF_epsilon_x,1);
IRF_emp_epsilon_y = mean(IRF_epsilon_y,1);


% Define the time periods (assuming each IRF is over 3 periods)
periods = 0:4;

% Create figure and subplots
figure;

% Plot eta_x comparison
subplot(2, 2, 1);
plot(periods, IRF_theoretical_eta_x, 'LineWidth', 2, 'DisplayName', 'Theoretical');
hold on;
plot(periods, IRF_emp_eta_x, 'LineWidth', 1.5, 'DisplayName', 'Empirical');
title('IRF of x for a \eta shock');
xlabel('Periods');
ylabel('Response');
legend('show');
grid on;
hold off;

% Plot eta_y comparison
subplot(2, 2, 2);
plot(periods, IRF_theoretical_eta_y, 'LineWidth', 2, 'DisplayName', 'Theoretical');
hold on;
plot(periods, IRF_emp_eta_y, 'LineWidth', 1.5, 'DisplayName', 'Empirical');
title('IRF of y for a \eta shock');
xlabel('Periods');
ylabel('Response');
legend('show');
grid on;
hold off;

% Plot epsilon_x comparison
subplot(2, 2, 3);
plot(periods, IRF_theoretical_epsilon_x, 'LineWidth', 2, 'DisplayName', 'Theoretical');
hold on;
plot(periods, IRF_emp_epsilon_x, 'LineWidth', 1.5, 'DisplayName', 'Empirical');
title('IRF of x for a \epsilon shock');
xlabel('Periods');
ylabel('Response');
legend('show');
grid on;
hold off;

% Plot epsilon_y comparison
subplot(2, 2, 4);
plot(periods, IRF_theoretical_epsilon_y, 'LineWidth', 2, 'DisplayName', 'Theoretical');
hold on;
plot(periods, IRF_emp_epsilon_y, 'LineWidth', 1.5, 'DisplayName', 'Empirical');
title('IRF of y for a \epsilon shock');
xlabel('Periods');
ylabel('Response');
legend('show');
grid on;
hold off;

    


