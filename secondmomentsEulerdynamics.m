% Strong Convergence and Stability Analysis of Stochastic Euler dynamics 

clear
u0 = [1.0;1.0]; % inital condition - column vector 
T_end = 60; 

% u' = Au 
alpha = 2;
beta = 1; 

% Sampling waiting times
hs = [0.125, 0.25, 0.5,1.0]*alpha/(alpha^2 + beta^2);

J= 100000;

Ts = 0:1:T_end; 
N_Ts = size(Ts,2);%number of collumns 

for i = 1:4
 
    U_all{i} = zeros(2,J,N_Ts);
   
    h = hs(i);
    disp(['h = ',num2str(h)])
    U_diff = zeros(J,N_Ts);
    U_all{i}(:,:,1) = u0.*ones(1,J); 

    for j = 1:J

        if mod(j,50000) == 0

            disp(['Iteration j = ',num2str(j)]) %see progress every 50,000 steps 
        end
        
        for nt = 2:N_Ts
    
            T = 0;
            DT = [];
            ijk = 1;
            DT_new = exprnd(h,ceil(10*T_end/h),1);
                while T(end) < Ts(nt)
                    T = [T T(end)+DT_new(ijk)];
                    DT = [DT DT_new(ijk)];
                    ijk = ijk+1;
                end
            T(end) = Ts(nt);
            DT(end) = Ts(nt) - T(size(T,2)-1);
            N_T = size(DT,2);
        
        
            U = zeros(2,N_T+1);
            U(:,1) = u0;
            for k = 1:N_T
                U(:,k+1) = U(:,k) + DT(k)*f(U(:,k));
            end
            U_all{i}(:,j,nt) = U(:,end);
        
        end
    end



U_norm_squared = squeeze(sum(U_all{i}.^2,1));
plot_means = mean(U_norm_squared,1);
plot_std = std(U_norm_squared ,0,1); % unbiased estimator 

%A = [0 1; -4 -2];
A = [-2 -1; 1 -2];

u_det = zeros(2, length(Ts));

for nt = 1:length(Ts)
    u_det(:,nt) = expm(Ts(nt)*A)*u0;
end

u_det_norm2 = sum(u_det.^2,1);

figure(1)
subplot(2,3,i)


semilogy(Ts, plot_means,'ko-','LineWidth',1.5,'MarkerSize',3,...
        'MarkerEdgeColor','black',...
        'MarkerFaceColor','black')
hold on

semilogy(Ts, plot_means+plot_std,'k--','LineWidth',0.75)

semilogy(Ts, u_det_norm2, 'b-', 'LineWidth', 1.5)

k2 = (1-sqrt(1-8*alpha*h + 16*(alpha^2 + beta^2)*h^2))/(2*h); %rate 
semilogy(Ts, exp(-k2*Ts), 'g--', 'Linewidth' , 0.75)

hold off

title(['$h = ',num2str(hs(i)),'$'],'Interpreter','latex','FontSize',17)
   
set(gca,'FontSize',17)
end

legend('$\widehat{\mathrm{E}}[\|V(t)\|^2]$','$(\widehat{\mathrm{E}}+ \widehat{\mathrm{SD}})[\|V(t)\|^2]$','exact $\|u(t)\|^2$','$\exp\left(\frac{1-\sqrt{1-16 h + 80h^2}}{2h}\right)$','Interpreter','latex','Location','southwest','FontSize',17);


save('SEDstability2.mat','U_all','Ts',' u_det_norm2')

function y = f(u)
    y = [-2*u(1)-u(2); u(1)-2*u(2)];
end
