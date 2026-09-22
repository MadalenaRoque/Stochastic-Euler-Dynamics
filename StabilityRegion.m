%Stability Domain 

[x,y] = meshgrid(linspace(-1,0.5,500), linspace(-0.5,0.5,500));
z = x + 1i*y;

stable = abs(z + 1/4) < 1/4;

contourf(x,y,stable,[1 1],'LineColor','none')
colormap([0.8 0.8 0.8])   % grey fill

axis equal
xlabel('Re($\lambda h$)','Interpreter','latex','FontSize',14)
ylabel('Im($\lambda h$)','Interpreter','latex','FontSize',14)

set(gca,'FontSize',14)
grid off
