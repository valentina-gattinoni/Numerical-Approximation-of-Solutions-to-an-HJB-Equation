%% Parameters       
clear
clc

h_plus = 80;        
h_minus = 50; 
E = 50;
coef=0.001;
N=30;

%% Plot 1: variation of E, w0

[w0_E20, w1_E20, h_values_all] = Nsv1_param(20, h_minus, h_plus, coef);
[w0_E50, w1_E50, ~] = Nsv1_param(50, h_minus, h_plus, coef);
[w0_E100, w1_E100, ~] = Nsv1_param(100, h_minus, h_plus, coef);

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_E20(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_E50(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_E100(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 10;
limy = 1000;
stepy = 100;
xlim([0, limx]); 
ylim([0, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'E=20', 'E=50', 'E=100'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 2: variation h_minus, w0
[w0_hm30, w1_hm30, ~] = Nsv1_param(E, 30, h_plus, coef);
[w0_hm40, w1_hm40, ~] = Nsv1_param(E, 40, h_plus, coef);
[w0_hm50, w_hm50, ~] = Nsv1_param(E, 50, h_plus, coef);

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_hm30(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_hm40(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_hm50(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 10;
limy = 500;
stepy = 50;
xlim([0, limx]); 
ylim([0, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'h_{-}=30', 'h_{-}=40', 'h_{-}=50'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 3: variation of coef, w0 - FULL PICTURE
[w0_coef500, w1_coef500, ~] = Nsv1_param(E, h_minus, h_plus, 1/500);
[w0_coef1000, w1_coef1000, ~] = Nsv1_param(E, h_minus, h_plus, 1/1000);
[w0_coef2000, w1_coef2000, ~] = Nsv1_param(E, h_minus, h_plus, 1/2000);

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_coef500(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_coef1000(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_coef2000(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 10;
limy = 500;
stepy = 50;
xlim([0, limx]); 
ylim([0, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'x^{2}/500', 'x^{2}/1000', 'x^{2}/2000'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 4: variation of coef, w0 - ZOOM

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_coef500(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_coef1000(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_coef2000(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 5;
limy = 500;
stepy = 10;
xlim([50, limx]); 
ylim([440, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'x^{2}/500', 'x^{2}/1000', 'x^{2}/2000'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 5: variation h_plus, w0 - FULL PICTURE
[w0_hp70, w1_hp70, ~] = Nsv1_param(E, h_minus, 70, coef);
[w0_hp80, w1_hp80, ~] = Nsv1_param(E, h_minus, 80, coef);
[w0_hp90, w1_hp90, ~] = Nsv1_param(E, h_minus, 90, coef);

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_hp70(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_hp80(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_hp90(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 10;
limy = 500;
stepy = 50;
xlim([0, limx]); 
ylim([0, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'h_{+}=70', 'h_{+}=80', 'h_{+}=90'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;

%% Plot 6: variation h_plus, w0 - ZOOM

figure('Position', [100, 100, 600, 400]); % [x, y, width, height]
plot(h_values_all, w0_hp70(:,N), 'Color', [0, 50, 153]/256, 'LineWidth', 1.3); % Blue
hold on;
plot(h_values_all, w0_hp80(:,N), 'Color', [255, 180, 0]/256, 'LineWidth', 1.3); % Yellow
hold on;
plot(h_values_all, w0_hp90(:,N), 'Color', [255, 75, 0]/256, 'LineWidth', 1.3); % Red
hold off;

% Set x and y limits manually
limx = 100;
stepx = 5;
limy = 500;
stepy = 10;
xlim([50, limx]); 
ylim([450, limy]); 

xlabel('h', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('w_{0}', 'FontSize', 12, 'FontWeight', 'bold');
legend({'h_{+}=70', 'h_{+}=80', 'h_{+}=90'}, 'FontSize', 11, 'Location', 'best');
xticks(0:stepx:limx); 
yticks(0:stepy:limy);
set(gca, 'FontName', 'Arial', 'FontSize', 9);
grid on;