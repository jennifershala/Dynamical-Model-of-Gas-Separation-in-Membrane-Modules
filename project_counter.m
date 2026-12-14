
clear all;

N = 10;

% GEOMETRY FROM COKER'S
geometry = struct('L', 0.8, ...
                  'Nf', 500000, ...
                  'D', 0.3048, ...
                  'Di', 150*1e-6, ...
                  'Do', 300*1e-6);

% permenace conversion GPU -> mol/Pa.s.m2
permeances = [22.7, 0.7]*(3.346*1e-13*1e3);

nR_F_SS = 5;
nP_F_SS = 0;
feed_SS = [nR_F_SS,nP_F_SS];

xR_F_SS = 0.2;
xP_F_SS = 0;

% conditions inside the membrane
% T [kelvin], P [Pa]
conditions_SS = struct('T', 273.15 + 50, ...
                      'pR', 5.962*1e6, ...
                      'pP', 1.703*1e5);

% calculate initial conditions from steady state
% first use some guesses for fsolve

% COMMENT: FSOLVE CAN BE SENSITIVE TO WRONG GUESS
% Using feed values as guess for initial cond in compartments
xR_guess = xR_F_SS*ones(N,1);
xP_guess = xP_F_SS*ones(N,1);
y_guess = [xR_guess(:);xP_guess(:)];

initial_con = fsolve(@(y) model_SS_counter(y,N,feed_SS,xR_F_SS, xP_F_SS, ...
    permeances, geometry, conditions_SS), y_guess);
xR_init = initial_con(1:N,:);
xP_init = initial_con(N+1:2*N,:);

%===================================================================

% CALCULATION OF DYNAMIC RESPONSE

% new feed, i.e. a distrubance
nR_F = 5;
nP_F = 0;
feed = [nR_F,nP_F];

xR_F = 0.13;
xP_F = 0;

% conditions in membrane
conditions = struct('T', 273.15 + 50, ...
                   'pR', 5.96*1e6, ...
                   'pP', 1.7*1e5);

% results are xR and xP
tspan = [0,20];
time =  dimensionlessTime_counter(tspan, feed, N, geometry, conditions);

sol = ode15s(@(t,y) model_counter(t,y,N,feed, xR_F, xP_F, ...
    permeances, geometry,conditions), time, initial_con);
t_sol = sol.x;
xR_sol = sol.y(1:N,:);
xP_sol = sol.y(N+1:2*N,:);

% calculating stream profile
[nR_sol, nP_sol] = flowCalculator_counter(xR_sol, xP_sol, feed, ...
    permeances, geometry, conditions);

% Verifying dynamic solution with steady state solution for same
% distrubance
dyn_xR = xR_sol(:,end);
dyn_xP = xP_sol(:,end);

disp("====================================================")

SS_new = fsolve(@(y) model_SS_counter(y, N, feed, ...
    xR_F, xP_F, permeances, geometry,conditions), y_guess);
SS_xR = SS_new(1:N,:);
SS_xP = SS_new(N+1:2*N,:);

diff_xR = sum(dyn_xR - SS_xR);
diff_xP = sum(dyn_xP - SS_xP);

fprintf("Difference between endpoint, dynamic and " + ...
    "steady state for retentate: %.4f   and permeate: %.4f\n", diff_xR, diff_xP);

% comparing the profiles graphically
figure
subplot(2,2,1)
hold on
plot(t_sol, xR_sol)
plot(t_sol(end), SS_xR, '.')
title("x_R dynamics, counter-current")
xlabel("dimensionless time")
ylabel("molar fraction")
hold off

subplot(2,2,2)
hold on
plot(t_sol, xP_sol)
plot(t_sol(end), SS_xP, '.')
title("x_P dynamics, counter-current")
xlabel("dimensionless time")
ylabel("molar fraction")
hold off

subplot(2,2,3)
plot(t_sol, nR_sol)
title("n_R dynamics, counter-current")
xlabel("dimensionless time")
ylabel("dimensionless flow")

subplot(2,2,4)
plot(t_sol, nP_sol)
title("n_P dynamics, counter-current")
xlabel("dimensionless time")
ylabel("dimensionless flow")

%======================================================================

% find recovery, purity, stage cut
% first check if steady state has been reached

is_SS = ([xR_sol(:,end);xP_sol(:,end)] - ...
    [xR_sol(:,end-4);xP_sol(:,end-4)]);

disp("================================================================")
if is_SS < 1e-3
    disp("Solution has reached steady-state")
else
    disp("Solution has not reached steady-state, increase time horizon")
end
disp("================================================================")

% CALCULATION OF PURITY, RECOVERY AND STAGE-CUT

% normalized
co2_recovery = nP_sol(1,end)*xP_sol(1,end)/xR_F; 
permeate_purity = xP_sol(1,end);
stage_cut = nP_sol(1,end);

disp("Resulting data from solution (dimensionless), " + ...
    "using last compartment (outlet):")
fprintf("CO2 recovery: %.4f\n", co2_recovery);
fprintf("Permeate purity: %.4f\n", permeate_purity);
fprintf("Stage_cut: %.4f\n", stage_cut);

disp("================================================================")

%=======================================================================

% VALIDATION OF COKER'S RESULT

% SWEEP - comparing results

feed_flows = [3, 5, 10, 15, 20, 25, 30,35];
perm_side = [0, 0, 0, 0, 0, 0, 0,0];
feed_list = [feed_flows;perm_side];
% feed_flows = linspace(0,10)*(1000/22.414)/3600 * 377; % to convert to mol/s
concentrations = [0.05,0.10,0.20,0.40];
options = optimset('Display','off');

endpoint_R = zeros(numel(feed_flows),numel(concentrations));
endpoint_P = zeros(numel(feed_flows),numel(concentrations));
stage_cuts = zeros(numel(feed_flows),numel(concentrations));
CO2_removed = zeros(numel(feed_flows),numel(concentrations));

tspan_val = [0,200];

for j=1:numel(feed_flows)
    for i=1:numel(concentrations)
        feed_val = feed_list(:,j)';
        time_val = dimensionlessTime_counter(tspan_val,feed_val, N,geometry,conditions);
    
        xR_guess_val = concentrations(i)*ones(N,1);
        xP_guess_val = 0*ones(N,1);
        y_guess_val = [xR_guess_val(:); xP_guess_val(:)];

        % fprintf("run number: %d\n", j)
    
        init = fsolve(@(y) model_SS_counter(y,N,feed_val, concentrations(i), ...
            xP_F, permeances, geometry, conditions), y_guess_val,options);
    
        solv = ode15s(@(t,y) model_counter(t,y,N, feed_val, concentrations(i), ...
            xP_F, permeances, geometry, conditions), time_val, init);
        
        xR_sol = solv.y(1:N,:);
        xP_sol = solv.y(N+1:2*N,:);
    
        [nR_sol, nP_sol] = flowCalculator_counter(xR_sol, xP_sol,feed_val, ...
            permeances, geometry, conditions);
    
        endpoint_R(j,i) = xR_sol(end,end);
        endpoint_P(j,i) = xP_sol(1,end);

        CO2_removed(j,i) = (1 - nR_sol(end,end) * xR_sol(end,end)/concentrations(i));
    
        stage_cuts(j,i) = nP_sol(1,end);
    
    end
end

% SCALING FLOWS TO MATCH UNITS FROM COKER'S
A = (geometry.Nf*pi*geometry.Do*geometry.L);
feed_flows = feed_flows/((1000/22.414)/3600*A);


figure
subplot(1,2,1)
hold on
plot(feed_flows, CO2_removed, '-square');
xlabel("Feed flow m^3(STP)/m^2hr")
ylabel("% CO2 removed (x_P)")
ylim([0.3,1])
xlim([0, 10])
legend("5%", "10%", "20%", "40%")
grid on
hold off

subplot(1,2,2)
hold on
plot(feed_flows, stage_cuts, '-square')
xlabel("Feed flow m^3(STP)/m^2hr")
ylabel("Stage cut")
xlim([0, 10])
legend("5%", "10%", "20%", "40%")
grid on
hold off


%=======================================================================
%SENSITIVITY ANALYSIS


options = optimset('Display','off');
theta = 0:1:200;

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
       dimensionlessTime_counter(0:1:200, feed, N_list(i),geometry, conditions);
        ]);
end
time_arrays = ([time_arrays; ...
    dimensionlessTime_counter(0:1:200, feed, N_ref,geometry, conditions)]);

xR_guess_ref = xR_F_SS*ones(N_ref,1);
xP_guess_ref = xP_F_SS*ones(N_ref,1);
y_guess_ref = [xR_guess_ref;xP_guess_ref];

init_ref = fsolve(@(y) model_SS_counter(y,N_ref,feed_SS, xR_F_SS, xP_F_SS, permeances, geometry,conditions_SS), y_guess_ref);
sol_ref = ode15s(@(t,y) model_counter(t,y,N_ref,feed,xR_F, xP_F, permeances, geometry, conditions), time_arrays(end,:), init_ref);
sol_ref_comp = deval(sol_ref, dimensionlessTime_counter(theta, feed, N_ref, geometry, conditions));

xR_ref = []; 
xP_ref = [];

for i=1:numel(percentage)
    xR_ref = [xR_ref; sol_ref_comp(round(N_ref*percentage(i)),:)]; 
    xP_ref = [xP_ref; sol_ref_comp(N_ref + round(N_ref*percentage(i)),:)];
end

for i=1:numel(N_list)
    diff_temp = [];

    xR_guess_comp = xR_F_SS*ones(N_list(i),1);
    xP_guess_comp = xP_F_SS*ones(N_list(i),1);
    y_guess_comp = [xR_guess_comp;xP_guess_comp];

    % inital conditions
    init = fsolve(@(y) model_SS_counter(y,N_list(i),feed_SS, xR_F_SS, ...
        xP_F_SS, permeances, geometry, conditions_SS), y_guess_comp,options);

    % solver
    solv = ode15s(@(t,y) model_counter(t,y,N_list(i),feed, xR_F, xP_F, ...
    permeances, geometry, conditions), time_arrays(i,:), init);

    solv_N = deval(solv, dimensionlessTime_counter(theta,feed,N_list(i),geometry,conditions));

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
title("Compartment sensitivity, 25% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,2)
plot(N_list, difference(:,3), N_list, difference(:,4))
title("Compartment sensitivity, 50% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,3)
plot(N_list, difference(:,5), N_list, difference(:,6))
title("Compartment sensitivity, 75% length")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

subplot(2,2,4)
plot(N_list, difference(:,7), N_list, difference(:,8))
title("Compartment sensitivity, outlet")
ylabel("Difference in %")
xlabel("Number of compartments")
legend("difference for xR", "difference for xP")
grid on

%=================================================================

%SENSITIVITY ANALYSIS - checking recovery, purity and stage_cut

% N_list = ([50,100,200,400]);
N_list = ([10,20,40,80]);
options = optimset('Display','off');

rec = []; 
pur = [];
sc = [];

for i=1:numel(N_list)
    idx = N_list(i);

    xR_guess_comp = xR_F_SS*ones(N_list(i),1);
    xP_guess_comp = xP_F_SS*ones(N_list(i),1);
    y_guess_comp = [xR_guess_comp;xP_guess_comp];

    % inital conditions
    init = fsolve(@(y) model_SS_counter(y,idx,feed_SS, xR_F_SS, ...
        xP_F_SS, permeances, geometry, ...
        conditions_SS), y_guess_comp,options);

    time_val =  dimensionlessTime_counter(tspan, feed, idx, geometry, conditions);

    % solver
    solvv = ode15s(@(t,y) model_counter(t,y,idx,feed,xR_F, xP_F, ...
        permeances, geometry, ...
        conditions), time_val, init);

    xR_end = solvv.y(1:idx,:); 
    xP_end = solvv.y(idx+1:2*idx,:);

    [nR_sol, nP_sol] = flowCalculator_counter(xR_end, xP_end, feed, ...
        permeances, geometry, conditions);

    rec = [rec;nP_sol(1,end)*xP_end(end,end)/xR_F]; 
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