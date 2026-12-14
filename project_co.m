
clear all;

N = 10;

% feed/boundary conditions
feed_SS = struct('nR', 0.5, ...
                 'nP', 0, ...
                 'xR', 0.20, ...
                 'xP', 0);

% conditions inside the membrane
% T [kelvin], P [Pa]
conditions_SS = struct('T', 273.15+40, ...
                      'pR', 20*1e5, ...
                      'pP', 1*1e5);

% calculate initial conditions from steady state
% first use some guesses for fsolve
xR_guess = feed_SS.xR*ones(N,1);
xP_guess = feed_SS.xP*ones(N,1);
y_guess = [xR_guess;xP_guess];


initial_con = fsolve(@(y) model_SS_co(y,N,feed_SS,conditions_SS), y_guess);

%===================================================================
% DYNAMIC SOLUTION

% new feed, i.e. a distrubance
feed = struct('nR', 0.5, ...
              'nP', 0, ...
              'xR', 0.115, ...
              'xP', 0);

% conditions in membrane
conditions = struct('T', 273.15+40, ...
                   'pR', 20*1e5, ...
                   'pP', 1*1e5);

% results are xR and xP
tspan = [0,10];
time =  dimensionlessTime(tspan, feed, N, conditions);

sol = ode15s(@(t,y) model_co(t,y,N,feed, conditions), time, initial_con);
t_sol = sol.x;
xR_sol = sol.y(1:N,:);
xP_sol = sol.y(N+1:2*N,:);

% calculating stream profile
[nR_sol, nP_sol] = flowCalculator_co(xR_sol, xP_sol, feed, conditions);

% Verifying dynamic solution with steady state solution for same
% distrubance
dyn_xR = xR_sol(:,end);
dyn_xP = xP_sol(:,end);

disp("====================================================")

xR_guess = feed.xR*ones(N,1);
xP_guess = feed.xP*ones(N,1);
y_guess = [xR_guess;xP_guess];

SS_new = fsolve(@(y) model_SS_co(y, N, feed, conditions), y_guess);
SS_xR = SS_new(1:N);
SS_xP = SS_new(N+1:2*N);

diff_xR = dyn_xR - SS_xR;
diff_xP = dyn_xP - SS_xP;

% comparing the profiles graphically
figure
subplot(2,2,1)
hold on
plot(t_sol, xR_sol)
plot(t_sol(end), SS_xR, '.')
title("x_R dynamics, co-current")
xlabel("dimensionless time")
ylabel("molar fraction")
hold off

subplot(2,2,2)
hold on
plot(t_sol, xP_sol)
plot(t_sol(end), SS_xP, '.')
title("x_P dynamics, co-current")
xlabel("dimensionless time")
ylabel("molar fraction")
hold off

subplot(2,2,3)
plot(t_sol, nR_sol)
title("n_R dynamics, co-current")
xlabel("dimensionless time")
ylabel("dimensionless flow")

subplot(2,2,4)
plot(t_sol, nP_sol)
title("n_P dynamics, co-current")
xlabel("dimensionless time")
ylabel("dimensionless flow")

% %======================================================================
% 
% % find recovery, purity, stage cut
% % first check if steady state has been reached
% 
% is_SS = ([xR_sol(:,end);xP_sol(:,end)] - ...
%     [xR_sol(:,end-4);xP_sol(:,end-4)]);
% 
% disp("================================================================")
% if is_SS < 1e-3
%     disp("Solution has reached steady-state")
% else
%     disp("Solution has not reached steady-state, increase time horizon")
% end
% disp("================================================================")
% 
% % include recovery for ch4, also verify the ch4 purity (permeate)

% CALCULATING RESULTING PURITY, RECOVERY AND STAGE-CUT

% normalized
co2_recovery = nP_sol(end,end)*xP_sol(end,end)/feed.xR; 
permeate_purity = xP_sol(end,end);
stage_cut = nP_sol(end,end);

disp("Resulting data from solution (dimensionless), " + ...
    "using last compartment (outlet):")
fprintf("CO2 recovery: %.4f\n", co2_recovery);
fprintf("Permeate purity: %.4f\n", permeate_purity);
fprintf("Stage_cut: %.4f\n", stage_cut);
% 
% disp("================================================================")

% SENSITIVITY ANALSYSIS

options = optimset('Display','off');
theta = 0:1:100;

% let's say we want to look at 25, 50 and 75% of compartment
percentage = [0.25,0.5,0.75,1];
% N_list = [10,20,40,60,80,160];
N_list = [100,200,400,600,800];
difference = [];

% N_ref = 320;
N_ref = 1600;

time_arrays = [];
for i=1:numel(N_list)
    time_arrays = ([time_arrays;...
       dimensionlessTime(theta, feed, N_list(i),conditions);
        ]);
end
time_arrays = ([time_arrays; ...
    dimensionlessTime(theta, feed, N_ref, conditions)]);

xR_guess_ref = feed_SS.xR*ones(N_ref,1);
xP_guess_ref = feed_SS.xP*ones(N_ref,1);
y_guess_ref = [xR_guess_ref;xP_guess_ref];

init_ref = fsolve(@(y) model_SS_co(y,N_ref,feed_SS,conditions_SS), y_guess_ref);
sol_ref = ode15s(@(t,y) model_co(t,y,N_ref,feed, conditions), time_arrays(end,:), init_ref);
sol_ref_comp = deval(sol_ref, dimensionlessTime(theta, feed, N_ref, conditions));

xR_ref = []; 
xP_ref = [];

for i=1:numel(percentage)
    xR_ref = [xR_ref; sol_ref_comp(round(N_ref*percentage(i)),:)]; 
    xP_ref = [xP_ref; sol_ref_comp(N_ref + round(N_ref*percentage(i)),:)];
end

for i=1:numel(N_list)
    diff_temp = [];

    xR_guess_comp = feed_SS.xR*ones(N_list(i),1);
    xP_guess_comp = feed_SS.xP*ones(N_list(i),1);
    y_guess_comp = [xR_guess_comp;xP_guess_comp];

    % inital conditions
    init = fsolve(@(y) model_SS_co(y,N_list(i),feed_SS, conditions_SS), ...
        y_guess_comp,options);

    % solver
    solv = ode15s(@(t,y) model_co(t,y,N_list(i),feed, conditions), ...
        time_arrays(i,:), init);

    solv_N = deval(solv, dimensionlessTime(theta,feed,N_list(i),conditions));

    for j=1:numel(percentage)

        xR_end = solv_N(round(N_list(i)*percentage(j)),:); % 25% of length
        xP_end = solv_N(N_list(i) + round(N_list(i)*percentage(j)),:);

        eR = max(abs(xR_end - xR_ref(j,:)))./(max(xR_ref(j,:) - min(xR_ref(j,:))));
        eP = max(abs(xP_end - xP_ref(j,:)))./(max(xP_ref(j,:) - min(xP_ref(j,:))));

        diff_temp = [diff_temp, [eR,eP]];

    end
    difference = [difference; diff_temp];
end


disp("Difference of developed flow (of different lengths, " + ...
    "last time-step) compared to reference solution:")
disp(difference)

figure
subplot(2,2,1)
plot(N_list, difference(:,1), N_list, difference(:,2))
title("Comparing compartment sensitivity, 25% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,2)
plot(N_list, difference(:,3), N_list, difference(:,4))
title("Comparing compartment sensitivity, 50% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,3)
plot(N_list, difference(:,5), N_list, difference(:,6))
title("Comparing compartment sensitivity, 75% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,4)
plot(N_list, difference(:,7), N_list, difference(:,8))
title("Comparing compartment sensitivity, outlet")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on


%=================================================================

%SENSITIVITY ANALYSIS - checking recovery, purity and stage_cut

% N_list = ([50,100,200,400]);
N_list = ([10,20,40,80,160]);

options = optimset('Display','off');

rec = []; 
pur = [];
sc = [];

t = [0,40];

for i=1:numel(N_list)
    idx = N_list(i);

    xR_guess_comp = feed_SS.xR*ones(N_list(i),1);
    xP_guess_comp = feed_SS.xP*ones(N_list(i),1);
    y_guess_comp = [xR_guess_comp;xP_guess_comp];

    % inital conditions
    init = fsolve(@(y) model_SS_co(y,idx,feed_SS, ...
        conditions_SS), y_guess_comp,options);

    time_val =  dimensionlessTime(t, feed, idx, conditions);

    % solver
    solvv = ode15s(@(t,y) model_co(t,y,idx,feed,...
        conditions), time_val, init);

    xR_end = solvv.y(1:idx,:); 
    xP_end = solvv.y(idx+1:2*idx,:);

    [nR_sol, nP_sol] = flowCalculator_co(xR_end, xP_end, feed, conditions);

    rec = [rec;nP_sol(1,end)*xP_end(end,end)/feed.xR]; 
    pur = [pur;xP_end(end,end)];
    sc = [sc;nP_sol(1,end)];

end


figure
subplot(1,3,1)
plot(N_list, rec)
xlabel("N components")
ylabel("%CO2 recoveries")
grid on

subplot(1,3,2)
plot(N_list, pur)
xlabel("N components")
ylabel("purities")
grid on


subplot(1,3,3)
plot(N_list, sc)
xlabel("N components")
ylabel("stage-cuts")
grid on

%============================================

rec_inf = 2*rec(end) - rec(end-1);
pur_inf = 2*pur(end) - pur(end-1);
sc_inf = 2*sc(end) - sc(end-1);

% DIFFERENCES

rec_diff = [];
pur_diff = [];
sc_diff = [];

for i=1:numel(rec)
    rec_diff = [rec_diff, abs(rec(i)-rec_inf)/rec_inf];
    pur_diff = [pur_diff, abs(pur(i)-pur_inf)/pur_inf];
    sc_diff = [sc_diff, abs(sc(i)-sc_inf)/sc_inf];
end

figure
subplot(1,3,1)
loglog(N_list(1:end-1), rec_diff(1:end-1))
hold on
loglog(N_list(1:end-1), rec_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("%CO2 recoveries")
grid on
hold off


subplot(1,3,2)
loglog(N_list(1:end-1), pur_diff(1:end-1))
hold on
loglog(N_list(1:end-1), pur_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("purities")
grid on
hold off


subplot(1,3,3)
loglog(N_list(1:end-1), sc_diff(1:end-1))
hold on
loglog(N_list(1:end-1), sc_diff(1)./N_list(1:end-1))
xlabel("N components")
ylabel("stage-cuts")
grid on
hold off








