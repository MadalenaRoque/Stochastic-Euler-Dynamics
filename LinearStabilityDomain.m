%Strong convergence and Stability analysis of the stochastic Euler dynamics 
%Madalena Roque, University of Manchester, 2026 -
%
%Linear stability domain of stochastic Euler dyanmics 
%Linear stability domain of the deterministic forward Euler method 
%
%Probability density of exponential distribution Exp(1/h) where  
%stepsize parameter $h$ lies on the boundary of the stability domain
%of the Stochastic Euler dynamics. 

clear; 
% Parameter for drawing the circles
theta = linspace(0, 2*pi, 500);

% Linear stability domain of Forward Euler: centre (-1,0), radius 1 
x1 = -1 + cos(theta);
y1 = sin(theta);

% Linear stability domain of Stochastic Euler dynamics: centre (-1/4,0), radius 1/4
x2 = -1/4 + (1/4)*cos(theta);
y2 = (1/4)*sin(theta);


% Probability density 
x_1 = 0:0.01:2;
x_2 = 0:0.01:0.6;


lambda_1 = -2 + 1i; 

alpha_1 = -real(lambda_1);
beta_1 = imag(lambda_1);

h_1 = alpha_1 /(2*(alpha_1^2 + beta_1^2));
mu_1 = 1/h_1;

pdf_1 = mu_1 * exp(-mu_1 * x_1);

lambda_2 = -1 + 3i; 

alpha_2 = -real(lambda_2);
beta_2 = imag(lambda_2);

h_2 = alpha_2 /(2*(alpha_2^2 + beta_2^2));
mu_2 = 1/h_2;

pdf_2 = mu_2 * exp(-mu_2 * x_2);


figure; 
% Plot linear stability domains
subplot(1,3,1)
hold on 

fill(x1, y1, [0.83 0.83 0.83], 'EdgeColor', 'b', 'LineStyle', '--');
fill(x2, y2, [0.70 0.70 0.70], 'EdgeColor', 'r', 'LineStyle', '--');

axis equal;
grid on;
xlabel('$\mathrm{Re}(\lambda h)$', 'Interpreter', 'latex');
ylabel('$\mathrm{Im}(\lambda h)$', 'Interpreter', 'latex');
xlim([-2.2 0.2]);
ylim([-1.2 1.2]);
hold off

subplot(1,3,2)

%plot pdf of exponential distribution

H_1 = 2*alpha_1 /(alpha_1^2 + beta_1^2);

plot(x_1, pdf_1, 'LineWidth', 1.5, 'Color', 'k');

xline(h_1, '--r', 'LineWidth', 1.5);
xline(H_1, '--b', 'LineWidth', 1.5);
xlabel('t');
ylabel('Probability density');

subplot(1,3,3)
p1 = plot(x_2, pdf_2, 'LineWidth', 1.5, 'Color', 'k' );
H_2 = 2*alpha_2 /(alpha_2^2 + beta_2^2);
p2 = xline(h_2, '--r','LineWidth', 1.5); 
p3 = xline(H_2, '--b','LineWidth', 1.5);
xlabel('t');
ylabel('Probability density');

hold off;
lgd = legend([p1,p2,p3], {'$\frac{1}{h}\mathrm{exp}\left(-\frac{1}{h}t\right)$','$h= \alpha/(2(\alpha^2+\beta^2))$','$H = 2\alpha/(\alpha^2+\beta^2)$'},'Interpreter','latex');

lgd.Location = 'none';

% Set position manually
lgd.Position = [0.65 0.65 0.08 0.15];


