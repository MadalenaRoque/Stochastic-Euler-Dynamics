%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 - 
%
% Estimate mean square error of the stochastic Euler dynamics for 
% ODE u' = -u u(0) = 1 at time T=1 

clear
u0 = 1;
a = 1;
u = @(t) exp(-a*t)*u0; %exact solution

T_end = 1; 

h_val = 0.0001:0.00005:0.5;
N_Ts = numel(h_val);

J = 100000; % number of Monte Carlo Samples 

U_all = zeros(J,N_Ts);

for nt = 1:N_Ts
    
    h = h_val(nt);
    
    for j = 1:J
        
        DT_new = exprnd(h,ceil(10*T_end/h),1);
        T = [0;cumsum(DT_new)];
    
        idx = find(T >= T_end,1);

        %retain timesteps up to end time
        T = T(1:idx);
        T(end) = T_end;

        DT = diff(T);
        N_DT = numel(DT);
        
        U = zeros(N_DT+1,1);
        U(1) = u0;
        for k = 1:N_DT
            U(k+1) = U(k) - a*DT(k)*U(k);

        end
        U_all(j,nt) = U(end)-u(T_end);
       
    end

end

%log plot U_all against h to show global convergence rate 
set(gca,'FontSize',17)
plot_mse = mean(U_all.^2,1);

%centiles 
    q05 = quantile(U_all.^2, 0.05, 1);
    q95 = quantile(U_all.^2, 0.95, 1);

figure;

p1 = loglog (h_val, plot_mse, 'k-', 'LineWidth', 1.5);
hold on
% 5-95% band
    p2 = fill([h_val, fliplr(h_val)], ...
     [q05, fliplr(q95)], ...
     [0.9 0.3 0.3], ...
     'EdgeColor', 'none','FaceAlpha',0.20);

p3 = loglog(h_val,h_val.^2,'-','LineWidth',1.0);
hold off
p = polyfit(log(h_val), log(plot_mse), 1);
slope_rmse = p(1);
xlabel('h', 'FontSize',17 );
ylabel('MSE','Interpreter','latex')
legend([p1,p2,p3], {'$\widehat{\mathrm{E}}[\|V(t)-u(t)\|^2]$','$[q_5,q_{95}] \|V(t)-u(t)\|^2$','$h^2$'},'Interpreter','latex','Location','southeast', 'FontSize',17) 

save('GlobalConvLinear.mat','U_all')



