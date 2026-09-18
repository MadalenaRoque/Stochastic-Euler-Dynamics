% Estimate the root mean square truncation error of stochastic Euler
% dynamics for u' = u(1-u),
% u(0)=u0 
%Experiment with u_0 = 0.3 and u_0 = -2

clear

u0 = 0.3;
u_exact = @(t) u0*exp(t)./(1 - u0 + u0*exp(t));  % exact solution of logistic ODE
T_end = 1; %2^log_T_end;

hs = [0.1, 1];
Js = 100000;

Ts_coarse = 2.^(-8:0); % epsilon values(final times to test)
%Ts_refined = 2.^(-2:0.1:-1); % use this when u_0 < 0
%Ts = sort(unique([Ts_coarse Ts_refined]));
Ts = Ts_coarse; % u_0 = 0.3
N_Ts = size(Ts,2); % number of columns of Ts


% preallocate containers for errors 
for i = 1:3
    U_err_norm{i} = zeros(Js, N_Ts);
end 

% Monte-Carlo loops 
for i = 1:3

    for j = 1:Js
        
        for nt = 1:N_Ts
            if i == 3
                h = Ts(nt);
            else
                h = hs(i);
            end

            T=0;
            DT = [];
            ijk = 1;
            DT_new = exprnd(h,ceil(20*T_end/h),1);
                while T(end) < Ts(nt)
                
                    T = [T T(end)+DT_new(ijk)];
                    DT = [DT DT_new(ijk)];
                    ijk = ijk+1;
                end
                T(end) = Ts(nt);
                DT(end) = Ts(nt) - T(size(T,2)-1);
                N_T = size(DT,2);
        
        
                U = u0;
           
                for k = 1:N_T
                    U = U + DT(k)*U*(1-U);
                end
            
                U_err_norm{i}(j,nt) = norm(U-u_exact(Ts(nt)));

       end
   end
end
    

% Compute RMSE and plot

figure('Units','normalized','Position',[0.1 0.1 0.75 0.3])

for i = 1:3
    % Compute RMS errors for the i-th configuration
    plot_rmse = sqrt(mean(U_err_norm{i}.^2, 1));
    %plot_std = sqrt(sum((U_err_norm{i}-plot_rmse).^2,1)/(Js-1));
    
    subplot(2,3,i)
    p1 = loglog(Ts, plot_rmse, 'ko-', 'LineWidth', 1.5, ...
        'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
    hold on

    %add lines for mean+std, mean - std
    %p2 = loglog(Ts, plot_std, 'r--','Linewidth', 1);
    %loglog(Ts, plot_mean, 'g--','Linewidth', 1);
    %loglog(Ts, plot_rmse - plot_std, 'r--', 'LineWidth', 1); % avoid negative
   
    %reference slope 
    p2= loglog(Ts, Ts.^2, 'k--', 'LineWidth', 1.0);  % O(ε²) reference
    hold off
    grid off
    xlabel('$\varepsilon$','Interpreter','latex','FontSize',17)
    ylabel('RMS Error','Interpreter','latex', 'FontSize',17)
    if i == 3
        title('$h=\varepsilon$','Interpreter','latex','FontSize',17)
    else
        title(['$h=', num2str(hs(i)), '$'],'Interpreter','latex','FontSize',17)
    end
    set(gca,'FontSize',17)
end
lgd = legend([p1,p2],{'$\widehat{\mathrm{E}}[\|V(\varepsilon) -u(\varepsilon)\|^2]^{1/2}$','$\varepsilon^2$'},'Interpreter','latex','Location','southwest', 'FontSize',17);

lgd.Location = 'none';
lgd.Position = [0.1 0.1 0.30 0.1];