clear; clc; close all;

N = 4;
d = 0.001;
L = 0.025;
S = 0.050;
W_plate = 0.060;
k_al = 205;

T_base = 60;
T_amb = 25;
delta_T = T_base - T_amb;

g = 9.81;
beta = 1 / (273.15 + (T_base + T_amb)/2);
nu = 1.74e-5;
alpha = 2.47e-5;
k_air = 0.027;

b_array = linspace(0.001, 0.020, 250);
Heat_Flux = zeros(1, length(b_array));

for i = 1:length(b_array)
    b = b_array(i);
    
    W_active = (N * d) + ((N - 1) * b);
    
    if W_active > W_plate
        Heat_Flux(i) = NaN;
        continue;
    end
    
    A_footprint = W_active * S;
    
    Ra_prime = (g * beta * delta_T * b^4) / (nu * alpha * L);
    
    Nu_0 = ( (576 / (Ra_prime^2)) + (2.873 / sqrt(Ra_prime)) )^(-0.5);
    
    h = (Nu_0 * k_air) / b;
    
    m = sqrt((2 * h) / (k_al * d));
    fin_efficiency = tanh(m * L) / (m * L);
    
    A_fin = 2 * S * L;
    Q_fins = N * (fin_efficiency * h * A_fin * delta_T);
    
    A_gap = (N - 1) * b * S;
    Q_base = h * A_gap * delta_T;
    
    Q_total = Q_fins + Q_base;
    
    Heat_Flux(i) = Q_total / (A_footprint * 10000);
end

Ra_L = (g * beta * delta_T * L^3) / (nu * alpha);
b_opt_bar_cohen = 2.714 * L / (Ra_L^0.25);

[lmao, opt_idx] = min(abs(b_array - b_opt_bar_cohen));
HF_at_opt = Heat_Flux(opt_idx);

figure('Name', 'Theoretical Heat Flux Curve', 'Color', 'w', 'Position', [150, 150, 900, 500]);

plot(b_array * 1000, Heat_Flux, 'r-', 'LineWidth', 2.5);
hold on;

plot(b_opt_bar_cohen * 1000, HF_at_opt, '.', 'MarkerSize', 25, 'Color', 'k');
text(b_opt_bar_cohen * 1000 + 0.3, HF_at_opt, sprintf('Bar-Cohen Optimum\n(%.1f mm)', b_opt_bar_cohen*1000), 'FontSize', 11, 'FontWeight', 'bold');

xlabel('Fin Spacing, b (mm)', 'FontWeight', 'bold', 'FontSize', 12);
ylabel('Heat Flux (W / cm^2 of active base)', 'FontWeight', 'bold', 'FontSize', 12);
title('Theoretical Heat Flux vs. Fin Spacing (N=4)', 'FontSize', 14, 'FontWeight', 'bold');
grid on;
ax = gca; 
ax.FontSize = 11;
ylim([0, max(Heat_Flux) * 1.2]);

legend('Theoretical Profile', 'Bar-Cohen Optimum Spacing', 'Location', 'SouthEast', 'FontSize', 11);