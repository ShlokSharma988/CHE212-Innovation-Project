
clear; clc; close all;

W=0.060;        % base width (m)
S=0.060;        % base depth (m)
L=0.025;        % fin height (m)
d=0.001;        % fin thickness (m)
k_al=237;       % Al thermal conductivity
N=4;            % number of fins
T_amb=29;
Q_input=5.29;   
g=9.81;
nu=1.74e-5;
alpha=2.47e-5;
k_air=0.027;


b_exp_mm    = [19, 11, 4.8, 3];
b_exp       = b_exp_mm / 1000;
T_base_meas = [52.80, 54.20, 59.40, 60.10];   
model_names = {'M1','M2','M3','M4'};


T_theory = zeros(1,4);
for i = 1:4
    f = @(T) Q_of(T, b_exp(i), T_amb, S, L, d, k_al, N, ...
                  g, nu, alpha, k_air) - Q_input;
    T_theory(i) = fzero(f, [T_amb+0.1, T_amb+500]);
end

fprintf('%-6s %-8s %-12s %-12s\n', 'Model','b(mm)','T_theory','T_experiment');
fprintf('--------------------------------------\n');
for i = 1:4
    fprintf('%-6s %-8.1f %-12.2f %-12.2f\n', ...
            model_names{i}, b_exp_mm(i), T_theory(i), T_base_meas(i));
end

b_sw_mm = linspace(2, 25, 300);
T_curve = zeros(size(b_sw_mm));
for i = 1:length(b_sw_mm)
    f = @(T) Q_of(T, b_sw_mm(i)/1000, T_amb, S, L, d, k_al, N, ...
                  g, nu, alpha, k_air) - Q_input;
    T_curve(i) = fzero(f, [T_amb+0.1, T_amb+500]);
end

figure('Color','w');
plot(b_sw_mm, T_curve, 'b-', 'LineWidth', 1.5); hold on;
plot(b_exp_mm, T_base_meas, 'r-o', 'LineWidth', 1.5, ...
     'MarkerSize', 9, 'MarkerFaceColor','r');
for i = 1:4
    text(b_exp_mm(i)+0.4, T_base_meas(i)-1, model_names{i}, ...
         'FontSize', 11, 'FontWeight','bold');
end
xlabel('Fin Spacing, b (mm)', 'FontSize', 12);
ylabel('Base Temperature, T_{base} (\circC)', 'FontSize', 12);
title('Theoretical vs Experimental T_{base} (Insulated Base)');
legend('Theory (fin-only path)', 'Experiment', 'Location','NorthEast');
grid on; xlim([0 25]);

function Q = Q_of(T_base, b, T_amb, S, L, d, k_al, N, ...
                  g, nu, alpha, k_air)
    dT = T_base - T_amb;
    if dT<=0, Q=0; return; end
    beta  = 1/(273.15 + (T_base+T_amb)/2);
    Ra_p  = (g*beta*dT*b^4)/(nu*alpha*L);
    Nu    = (576/Ra_p^2 + 2.873/sqrt(Ra_p))^(-0.5);
    h_fin = Nu*k_air/b;
    m_fin = sqrt(2*h_fin/(k_al*d));
    eta   = tanh(m_fin*L)/(m_fin*L);
    % ONLY the fin path -- no unfinned base contribution
    Q = N*eta*h_fin*(2*S*L)*dT;
end