
clear; clc; close all;

W=0.060; S=0.060; L=0.025; d=0.001; k_al=237; N=4;
T_amb=29;
g=9.81; nu=1.74e-5; alpha=2.47e-5; k_air=0.027;
b_exp_mm    = [19, 11, 4.8, 3];
b_exp       = b_exp_mm / 1000;
T_base_meas = [55.9, 58.4, 60.3, 60.1];   
model_names = {'M1','M2','M3','M4'};

fprintf('%-6s %-8s %-8s %-8s %-10s %-10s %-10s %-10s %-10s %-10s \n','Model','b(mm)','T_base','dT','beta','Ra_p','Nu_0','h_fin','mL','eta');
fprintf('%s\n', repmat('-',1,126));

for i = 1:4
    T_base = T_base_meas(i);
    b = b_exp(i);
    dT = T_base - T_amb;
    
    beta  = 1/(273.15 + (T_base+T_amb)/2);
    Ra_p  = (g*beta*dT*b^4)/(nu*alpha*L);
    Nu    = (576/Ra_p^2 + 2.873/sqrt(Ra_p))^(-0.5);
    h_fin = Nu*k_air/b;
    m_fin = sqrt(2*h_fin/(k_al*d));
    mL    = m_fin*L;
    eta   = tanh(mL)/mL;
    
    
    fprintf('%-6s %-8.1f %-8.2f %-8.2f %-10.3e %-10.3f %-10.4f %-10.3f %-10.4f %-10.4f\n',model_names{i}, b_exp_mm(i), T_base, dT, beta, Ra_p, Nu, h_fin, mL, eta);
end

