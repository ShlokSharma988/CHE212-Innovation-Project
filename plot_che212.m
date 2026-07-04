clear; clc; close all;

% 1. Geometry & Parameters
W = 0.06;
S = 0.05;     
L = 0.025;    
d = 0.001;    
k_al = 205;
N = 4;
T_base_theory = 60;          
T_amb = 29;                  
dT = T_base_theory - T_amb;

g = 9.81;
beta = 1/(273.15 + (T_base_theory + T_amb)/2);
nu = 1.74e-5;
alpha = 2.47e-5;
k_air = 0.027;

% 2. Experimental Data
b_exp_mm = [19, 11, 4.8, 3];           
b_exp = b_exp_mm / 1000;            
T_base_exp = [52.8, 54.2, 59.4, 60.1];   
T_tip_exp = [49.9, 50.8, 55.1, 59.9];   
dT_fin_exp = T_base_exp - T_tip_exp;     

% 3. Theoretical Curve
b_sweep = linspace(0.0015, 0.025, 400);   
Ra_sweep = (g * beta * dT * b_sweep.^4) / (nu * alpha * L);
Nu_sweep = (576 ./ Ra_sweep.^2 + 2.873 ./ sqrt(Ra_sweep)).^(-0.5);
h_sweep  = Nu_sweep .* k_air ./ b_sweep;

Ra_exp = (g * beta * dT * b_exp.^4) / (nu * alpha * L);
Nu_exp = (576 ./ Ra_exp.^2 + 2.873 ./ sqrt(Ra_exp)).^(-0.5);
h_exp  = Nu_exp .* k_air ./ b_exp;

% Plot 1: h vs spacing
figure(1);
plot(b_sweep*1000, h_sweep, 'b-', 'LineWidth', 1.5); 
hold on;
plot(b_exp_mm, h_exp, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
for i = 1:4
    text(b_exp_mm(i) + 0.5, h_exp(i) - 0.3, ['Model ' num2str(i)]);
end
xlabel('Fin Spacing, b (mm)');
ylabel('Heat Transfer Coefficient, h (W/m^2K)');
title('h vs. Spacing');
grid on;
legend('Theoretical', 'Experimental', 'Location', 'SouthEast');

% Plot 2: T_base vs spacing
figure(2);
plot(b_exp_mm, T_base_exp, 'ro-', 'LineWidth', 1.5, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hold on;
for i = 1:4
    text(b_exp_mm(i) + 0.5, T_base_exp(i) + 0.3, ['Model ' num2str(i)]);
end
xlabel('Fin Spacing, b (mm)');
ylabel('Measured T_{base} (C)');
title('T_{base} vs Spacing');
grid on;

% Plot 3: Fin gradient vs spacing
figure(3);
plot(b_exp_mm, dT_fin_exp, 'bs-', 'LineWidth', 1.5, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
hold on;
for i = 1:4
    text(b_exp_mm(i) + 0.5, dT_fin_exp(i) + 0.15, ['Model ' num2str(i)]);
end
xlabel('Fin Spacing, b (mm)');
ylabel('T_{base} - T_{tip} (C)');
title('Fin Gradient vs b');
grid on;