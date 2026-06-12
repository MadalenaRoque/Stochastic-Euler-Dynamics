%Global Convergence rate 

% global lipschitz function u' = -u u(0) = 1

clear
u0 = 1;
a = 1;
u = @(t) exp(-a*t)*u0;

T_end = 1; 

h_val = 0.0001:0.00005:0.5;
N_Ts = numel(h_val);

J = 100000; % number of Monte Carlo Samples 

U_all = zeros(J,N_Ts);

for j = 1:J
    for nt = 1:N_Ts
        h = h_val(nt);
         
        T = 0;
        DT = [];
        ijk = 1;
        DT_new = exprnd(h,ceil(10*T_end/h),1);
        while T(end) < T_end
            T = [T T(end)+DT_new(ijk)];
            DT = [DT DT_new(ijk)];
            ijk = ijk+1;
        end
        T(end) = T_end;
        DT(end) = T_end - T(size(T,2)-1);
        N_T = size(DT,2);
        
        U = zeros(N_T+1,1);
        U(1) = u0;
        for k = 1:N_T
            U(k+1) = U(k) - a*DT(k)*U(k);

        end
        U_all(j,nt) = U(end)-u(T_end);
       
    end

end

%log plot U_all against h to show global convergence rate 
set(gca,'FontSize',14)
plot_rmse = sqrt(mean(U_all.^2));
plot_sd = std(U_all);
figure;
p1 = loglog (h_val, plot_rmse, 'k--');
hold on
p2 = loglog (h_val, plot_rmse + plot_sd, 'r--');
loglog (h_val, max(plot_rmse - plot_sd,0), 'r--');
p3 = loglog(h_val,h_val,'g--.','LineWidth',1.0);
hold off
p = polyfit(log(h_val), log(plot_rmse), 1);
slope_rmse = p(1);
xlabel('h', 'FontSize',14 );
legend([p1,p2,p3], {'$\widehat{\mathrm{E}}[\|V(t)-u(t)\|^2]^{1/2}$','$(\widehat{\mathrm{E}}\pm \widehat{SD})[\|V(t)-u(t)\|]$','$h$'},'Interpreter','latex','Location','southeast', 'FontSize',14) 




