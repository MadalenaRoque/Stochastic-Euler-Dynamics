%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 - 
%
%Stability of stochastic Euler dynamics for ODE u'=Au with u(0)= [1,1]
%A = [0 1; -4 -2]
%A = [-2 -1; 1 -2];
%load results and plot figures

clear
load("/Users/user/Documents/MATLAB/SEDStrongConv+Stability/SEDstability2.mat")

%alpha = 1; 
%beta = sqrt(3);

alpha = 2; 
beta = 1;

hs = [0.125, 0.25, 0.5,1.0]*alpha/(alpha^2 + beta^2);

u0 = [1.0;1.0]; % inital condition - column vector 
T_end = 60;
%A = [0 1; -4 -2];

A = [-2 -1; 1 -2];

Ts = 0:1:T_end; 
u_det = zeros(2, length(Ts));

for nt = 1:length(Ts)
    u_det(:,nt) = expm(Ts(nt)*A)*u0; 


end

u_det_norm2 = sum(u_det.^2,1);

for i = 1:4
    h = hs(i);
    figure(1)
    subplot(2,2,i)

    p = get(gca, 'Position');
    set(gca, 'Position', [p(1), p(2), 0.22, 0.32])

    semilogy(Ts, plot_means{i},'k-','LineWidth',1.5,'MarkerSize',3,...
        'MarkerEdgeColor','black',...
        'MarkerFaceColor','black')
    hold on


    x_fill = [Ts, fliplr(Ts)];
    y_fill = [plot_means{i} + plot_sd{i}, fliplr(plot_means{i})];

    fill(x_fill, y_fill, 'r', ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none');


    semilogy(Ts, u_det_norm2, 'b-', 'LineWidth', 1.5)

    k2 = (1-sqrt(1-8*alpha*h + 16*(alpha^2 + beta^2)*h^2))/(2*h); %rate 
    semilogy(Ts, exp(-k2*Ts), '-', 'Linewidth' , 0.75)

    hold off

    title(['$h = ',num2str(hs(i)),'$'],'Interpreter','latex','FontSize',17)
   
    set(gca,'FontSize',17)
    
    if i == 4

        yticks([1e-100 1e-50 1 1e+50])
    yticklabels({'10^{-100}', '10^{-50}', '10^{0}', ...
                 '10^{50}'})

    else
        ylim([1e-100,1e+5])

        yticks([1e-100 1e-50  1])
    yticklabels({'10^{-100}', '10^{-50}', ...
                 '10^{0}'})

    end
    xlabel('$t$', 'Interpreter','latex' )
end

legend('$\widehat{\mathrm{E}}[\|V(t)\|^2]$','$(\widehat{\mathrm{E}}+ \widehat{\mathrm{SD}})[\|V(t)\|^2]$','exact $\|u(t)\|^2$','$\exp\left(\frac{1-\sqrt{1-16 h + 80h^2}}{2h}\right)$','Interpreter','latex','Location','southwest','FontSize',17);
