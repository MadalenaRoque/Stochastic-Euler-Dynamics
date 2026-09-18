%Lorenz system 
f = @(u) [10*(u(2) - u(1));u(1)*(28 - u(3)) - u(2);u(1)*u(2) - 8/3*u(3)];
u0 =  [-10;-1;40];


T_end = 15;

h = 10.^(-6);

%common time grid 
t = 0:h:T_end;
n_t = length(t);

M = 20; %number of trajectories simulated 

U = cell(1, M);


U_interp= zeros(3,n_t,M);


Tcell = cell(1, M);


for m = 1:M
    fprintf('Simulating trajectory %d/%d...\n', m, M);
   T = 0;
   DT = [];
        DT_new = exprnd(h,ceil(10*T_end/h),1);
        i = 1; % counter
        while T(end) < T_end
            T = [T T(end)+DT_new(i)];
            DT = [DT DT_new(i)];
            i = i+1;
        end
        T(end) = T_end;
        DT(end) = T_end - T(end-1);
        N_DT = size(DT,2); %number of random step sizes generated
        u = zeros(3, N_DT + 1); % Initialize the state variable for the Lorenz system

        u(:,1) = u0; % Set the initial condition
    for j = 2:N_DT+1
       u(:,j) = u(:,j-1) + DT(j-1) * f(u(:,j-1)); % Update the state using the Lorenz equations
    end

    U_interp(1,:,m) = interp1(T, u(1,:), t, 'linear'); 
    U_interp(2,:,m) = interp1(T, u(2,:), t, 'linear'); 
    U_interp(3,:,m) = interp1(T, u(3,:), t, 'linear'); 

    

    U{1, m} = u; %store each trajectory
    Tcell{1, m} = T;
end

save('LorenzSED.mat','U', 'Tcell','U_interp','t','M')


figure;
for k=1:3
    subplot(3,2,2*k-1)
    hold on 
    for m = 1:M
        plot(Tcell{1,m}, U{1,m}(k,:), 'Linewidth',1,'Color', [0 0 0 0.3])
    end
    hold off
set(gca,'FontSize',17)
end

for k=1:3
    q25 = quantile(U_interp(k,:,:), 0.25, 3);
    q75 = quantile(U_interp(k,:,:), 0.75, 3);
    subplot(3,2,2*k)
        plot(t,mean(U_interp(k,:,:),3),'r-', 'Linewidth', 1)  
        hold on 
        fill([t, fliplr(t)], ...
         [q25, fliplr(q75)], ...
        [0.9 0.3 0.3], ...
        'EdgeColor', 'none','FaceAlpha',0.30);
        hold off
set(gca,'FontSize',17)
end

for k = 1:3
    linkaxes([subplot(3,2,2*k-1), subplot(3,2,2*k)], 'y')
end

 