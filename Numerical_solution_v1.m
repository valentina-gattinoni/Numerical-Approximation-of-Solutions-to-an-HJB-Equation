%% Numerical Implementation of the problem

% The following script implements the numerical solution for the HJB
% equation arising from the reduced stochastic control problem using a
% finite difference scheme which leads to the resolution of a controlled
% Markov chain problem, see e.g. (Kushner and Dupuis, 2013)

% Author: Valentina Gattinoni (valentina.gattinoni@mail.polimi.it)

clear
clc

%% Model parameters

h_bar = 100;        % maximum water level inside the dam
h_plus = 80;        % critical water level
h_minus = 50;       % minimal water level to produce electricity
beta_bar = 0.01;    % maximum flow of the spillover

E = 50;             % energy production normalized for unit of service             
h0 = -1;            % turbine position with respect to the dam
chi=0.05;           % standard waste for a turbine of type Francis
k=0.1;              % switch cost

mu=0.1;             % expected river flow level
sigma = 0.05;       % volatility of the river flow level

lambda=0.1;         % return of standard price model         
gamma=0.05;         % volatility of standard price model
r=0.2;              % discount rate
rho=0.04;           % correlation between brownian motions
g=9.806;            % gravity acceleration
S=1;                % renormalized surface

%% Discretization grid parameters 

N=30;                                           % number of iterations
delta = h_bar/1000;                                  % water level discretization step

h_values_int1 = 0:delta:(h_minus - delta);        % h grid from 0 to h_minus
 

h_values_int2 = (h_minus):delta:(h_bar - delta);  % h grid from h_minus to h_bar
h_values_all = delta:delta:(h_bar - delta);       % full grid
%h_values_all = [h_values_all, 100];

%% Auxiliary quantities to formulate the problem

h1 = @(h) h + delta;
h2 = @(h) h - delta;
mu_h_i = @(h, beta, ii) mu + sigma * gamma * rho - ii * (E / (S*g * (1 - chi))) * ...
    (1 / (h - h0)) - beta * sqrt(2 * g * (h - h0));
Q_delta = @(h, beta, ii) abs(mu_h_i(h, beta, ii)) * delta + sigma^2;
Deltat_delta = @(h, beta, ii) delta^2 / Q_delta(h, beta, ii);
p1 = @(h, beta, ii) (sigma^2 / 2 + delta * max(mu_h_i(h, beta, ii), 0)) / Q_delta(h, beta, ii);
p2 = @(h, beta, ii) (sigma^2 / 2 - delta * min(mu_h_i(h, beta, ii), 0)) / Q_delta(h, beta, ii);
G_i_h = @(h, ii) ii*E - 0.001*(max((h - h_plus),0))^2;

%% Initialization of the solutions

w0 = zeros(length(h_values_all)+1,N);     % every column is an iteration
w1 = zeros(length(h_values_all)+1,N);     % every column is an iteration

%% Iterative Scheme for equation (2) of the system

for n = 2:N     
  
    ii_value=0;     % only w0 involved

    for i = 2:length(h_values_int1)
        
        % Construct the solution for every h
        h = h_values_int1(i);
        
        % Evaluate w0 in h1
        target_value1 = h1(h);
        %[~, idx1] = min(abs(h_values_int1 - target_value1));
        %result1 = w0(idx1,n-1);
        result1 = w0(fix(target_value1*10),n-1);

        % Evaluate w0 in h1
        target_value2 = h2(h);
        %[~, idx2] = min(abs(h_values_int1 - target_value2));
        %result2 = w0(idx2,n-1);
        if target_value2==0
            result2 = w0(fix(target_value2*10+1),n-1);
        else 
            result2 = w0(fix(target_value2*10),n-1);
        end

        % Compute p1*w0(h1)+p2*w0(h2) with beta=0 and beta=beta_bar
        sum_term_Beta0 = p1(h,0,ii_value)*result1 + p2(h,0,ii_value)*result2;
        sum_term_BetaBar = p1(h,beta_bar,ii_value)*result1 + p2(h,beta_bar,ii_value)*result2;

        % Compute the fraction with beta=0 and beta=beta_bar
        value_Beta0 = (sum_term_Beta0 + G_i_h(h,ii_value)*Deltat_delta(h,0,ii_value))/ ...
            (1+(r-lambda)*Deltat_delta(h,0,ii_value));
        value_BetaBar = (sum_term_BetaBar + G_i_h(h,ii_value)*Deltat_delta(h,beta_bar,ii_value))/ ...
            (1+(r-lambda)*Deltat_delta(h,beta_bar,ii_value));

        % Compute the maximum of the fraction over beta in {0, beta_bar}
        maxvalue = max(value_BetaBar, value_Beta0);
        w0(fix(h*10),n) = maxvalue;
       

    end  
%w0(fix(h*10)+1,2:n)=w1(i,n)+k;
end
%w1(i+1,2:n)=w0(i,n)-k;
% Boundary condition
w1(i,2:n)=w0(i,n)-k;
%w0(i,2:n)=w1(i,n)-k;
%% Iterative scheme for equation (1) of the system

for n = 2:N 
   
    for z = 1:2     % Both w0 and w1 involved, split the 2 cases

        if z==2     % Case 1: w1
            ii_value=1;

            for i = 2:length(h_values_int2)

                % Construct the solution for every h
                h = h_values_int2(i);

                shift = (N/2);
        
                % Evaluate w1 in h1
                target_value1 = h1(h);
                %[~, idx1] = min(abs(h_values_int2 - target_value1));
                %result1 = w1(idx1+shift,n-1);
                result1 = w1(fix(target_value1*10),n-1);

                % Evaluate w1 in h2
                target_value2 = h2(h);
                %[~, idx2] = min(abs(h_values_int2 - target_value2));
                result2 = w1(fix(target_value2*10),n-1);

                % Compute p1*w0(h1)+p2*w0(h2) with beta=0 and beta=beta_bar
                sum_term_Beta0 = p1(h,0,ii_value)*result1 + p2(h,0,ii_value)*result2;
                sum_term_BetaBar = p1(h,beta_bar,ii_value)*result1 + p2(h,beta_bar,ii_value)*result2;
        
                % Compute the fraction with beta=0 and beta=beta_bar
                value_Beta0 = (sum_term_Beta0 + G_i_h(h,ii_value)*Deltat_delta(h,0,ii_value))/ ...
                    (1+(r-lambda)*Deltat_delta(h,0,ii_value));
                value_BetaBar = (sum_term_BetaBar + G_i_h(h,ii_value)*Deltat_delta(h,beta_bar,ii_value))/ ...
                    (1+(r-lambda)*Deltat_delta(h,beta_bar,ii_value));

                % Compute the maximum of the fraction over beta in {0, beta_bar}
                maxvalue = max(value_Beta0, value_BetaBar);
        
                % Last max comparison
                w0_prec = w0(fix(h*10),n-1);
                value2 = w0_prec - k;
                maxmaxvalue = max(maxvalue,value2);

                w1(fix(h*10),n) = maxmaxvalue;
        
            end

        else         % Case 2: w0
                ii_value=0;

                for i = 2:length(h_values_int2)
        
                % Construct the solution for every h
                h = h_values_int2(i);

                shift = (N/2);

                % Evaluate w0 in h1
                target_value1 = h1(h);
                %[~, idx1] = min(abs(h_values_int2 - target_value1));
                %result1 = w0(idx1+shift,n-1);
                result1 = w0(fix(target_value1*10),n-1);

                % Evaluate w0 in h2
                target_value2 = h2(h);
                %[~, idx2] = min(abs(h_values_int2 - target_value2));
                %result2 = w0(idx2+shift,n-1);
                result2 = w0(fix(target_value2*10),n-1);

                % Compute p1*w0(h1)+p2*w0(h2) with beta=0 and beta=beta_bar
                sum_term_Beta0 = p1(h,0,0)*result1 + p2(h,0,0)*result2;
                sum_term_BetaBar = p1(h,beta_bar,0)*result1 + p2(h,beta_bar,0)*result2;
        
                % Compute the fraction with beta=0 and beta=beta_bar
                value_Beta0 = (sum_term_Beta0 + G_i_h(h,0)*Deltat_delta(h,0,0))/ ...
                    (1+(r-lambda)*Deltat_delta(h,0,0));
                value_BetaBar = (sum_term_BetaBar + G_i_h(h,0)*Deltat_delta(h,beta_bar,0))/ ...
                    (1+(r-lambda)*Deltat_delta(h,beta_bar,0));
                maxvalue = max(value_BetaBar, value_Beta0);
        
                % Last max comparison
                w1_prec = w1(fix(h*10),n-1);
                value2 = w1_prec - k;
                maxmaxvalue=max(maxvalue,value2);

                w0(fix(h*10),n) = maxmaxvalue;

                end 
        end
    end

w0(1000,:) = 0;
w1(1000,:) = 0;

end

% Final condition
h_values_all = [h_values_all, 100];

%% Plot 1 - base scenario for w0

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue

% Set x and y limits manually
limx = 100;
stepx = 10;
limy = 500;
stepy = 50;
xlim([0, limx]); 
ylim([0, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 2: base scenario for w1

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w1(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue

% Set x and y limits manually
limx = 100;
stepx = 5;
limy = 500;
stepy = 50;
xlim([50, limx]); 
ylim([50, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{1}', 'FontSize', 12, 'FontWeight', 'bold');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;
