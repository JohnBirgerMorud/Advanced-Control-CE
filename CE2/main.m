%% Load data
data = load("data_position.mat");
Ts = data.Ts;

y1 = data.data{1}.y;
u1 = data.data{1}.u;

y2 = data.data{2}.y;
u2 = data.data{2}.u;

y3 = data.data{3}.y;
u3 = data.data{3}.u;


%% Process data

Gf_1 = getNonParametricModel(y1,u1, Ts);
Gf_2 = getNonParametricModel(y2,u2, Ts);
Gf_3 = getNonParametricModel(y3,u3, Ts);
[parametric_1, G_der1] = getParametricModel(y1,u1, Ts);
[parametric_2, G_der2] = getParametricModel(y2,u2, Ts);
[parametric_3, G_der3] = getParametricModel(y3,u3, Ts);

%% Frequency domain uncertainty - non-parametric models
freqs = ( pi /4096: pi /4096: pi ) / Ts;
opts = nyquistoptions;
opts.ConfidenceRegionDisplaySpacing = 3;
opts.ShowFullContour = 'off';
% Non - parametric models
figure() ;
nyquistplot(Gf_1 , freqs , opts, 'sd', 2.45);
%% Frequency domain uncertainty - parametric models
opts = nyquistoptions ;
opts.ConfidenceRegionDisplaySpacing = 3;
opts.ShowFullContour = 'off';

figure() ;
nyquistplot (G_der1, freqs, opts, 'sd', 2.45) ;


%% Compute weighting filter - W2 that bounds relative errors
Gmm = stack(1, parametric_1, parametric_2, parametric_3); 
G_nom = (parametric_1 + parametric_2 + parametric_3) / 3;
[Gu ,info] = ucover(Gmm, G_nom, N);
W2opt = info.W1opt;
% W2ss = info.W1;

%%
%% Manual W2 design and scaling

s = tf('s');

k  = 10^(-10/20);   % -10 dB low-frequency gain
wz = 1;
wp = 1000;

W2s = k*(s/wz + 1)/(s/wp + 1);
W2ss = ss(c2d(W2s, Ts, 'tustin'));

% Frequency grid
w = logspace(-1, log10(pi/Ts), 2000);

% Recompute relative errors
rel_1 = minreal((parametric_1 - G_nom)/G_nom);
rel_2 = minreal((parametric_2 - G_nom)/G_nom);
rel_3 = minreal((parametric_3 - G_nom)/G_nom);

% Magnitudes before scaling
rel1_mag = squeeze(abs(freqresp(rel_1, w)));
rel2_mag = squeeze(abs(freqresp(rel_2, w)));
rel3_mag = squeeze(abs(freqresp(rel_3, w)));

rel_max = max([rel1_mag(:), rel2_mag(:), rel3_mag(:)], [], 2);

W2_mag = squeeze(abs(freqresp(W2ss, w)));

% Compute required scale based on current W2ss
scale = 1.1 * max(rel_max ./ W2_mag(:));

% Apply scaling
W2ss = scale * W2ss;

% Check again after scaling
W2_mag = squeeze(abs(freqresp(W2ss, w)));
max_violation = max(rel_max - W2_mag(:));

fprintf('Scale factor = %.4f\n', scale);
fprintf('Maximum violation = %.4e\n', max_violation);

figure;
bodemag(rel_1, rel_2, rel_3, W2ss, w);
grid on;
legend('rel 1', 'rel 2', 'rel 3', 'W_2');
title('Multiplicative uncertainty bound');

figure;
bodemag(W1z, W2ss, w);
grid on;
legend('W_1', 'W_2');
title('Necessary condition for robust performance');
%% 
model_order = 6;
G_c = d2c(ssest(Gf_3, model_order, 'Ts',Ts));
[A,B,C,D] = ssdata (G_c);

%% 2.2 H2 state feedback input disturbance optimization
yalmip('clear')
n = size(A,1);
m = size(B,2);
L = sdpvar(n, n, 'symmetric');
Y = sdpvar(m, n, 'full');
Z = sdpvar(m, m,'symmetric');

obj = trace(C*L*C') + trace(Z);
epsilon = 1e-06;
lmi1 = A*L + L*A' - B*Y - Y'*B' + B*B';
lmi = [
    L >= epsilon*eye(n), ...
    lmi1 <= -epsilon*eye(n), ...
    [Z Y; Y' L] >= epsilon*eye(m+n)
];

options = sdpsettings('solver','mosek');

sol = optimize(lmi,obj,options);

Lval = value(L);
Yval = value(Y);

K_sdp = Yval / Lval;

%% 2.2.5 Step response
A_cl_sdp = A - B*K_sdp;
[num, den] = ss2tf(A_cl_sdp, B, C, D);
G_yv_sdp = tf(num, den);

[y, t] = step(G_yv_sdp);
v = ones(size(t));
plotForReport(t, [y, v], 'Time [s]', 'Output', ["y(t)", "v(t)"], ...
    'LineWidth', 2);

%% 2.2.6 LQR
Q = C'*C;
R = eye(m,m);
[K_lqr,S,P] = lqr(A,B,Q,R);

A_cl_lqr = A-B*K_lqr;
[num, den] = ss2tf(A_cl_lqr, B, C, D);
G_yv_lqr = tf(num,den);

%% 2.3 H-inf control with output feedback

s = tf('s');
Ts = 0.002;

m = 0.5;
wb = 2.5;
k = 0.95;
eps = 1e-4;
W1_inv = (k*s + eps)/(m*(s+wb));
W1s = inv(W1_inv);
w = logspace(-1, log10(pi/Ts), 2000);
bodemag(W1s, W2ss, w);

W1z = c2d(W1s, Ts, 'tustin');
W1z = ss(W1z);

[K, CL, gamma] = mixsyn(G_nom, W1z, [], W2ss);

%% 2.3 plots 
S = feedback(1, G_nom*K);
T = feedback(G_nom*K, 1);
U = feedback(K,G_nom);

[y_r,t] = step(T); % step response of closed loop system
t_plot = [-Ts; t];
y_r = [y_r(1); y_r];
r_step = ones(size(t, 1), 1);
r_step = [0; r_step];

plotForReport(t_plot, [y_r, r_step], 'Time [s]', 'Output', ["y(t)", "r(t)"], ...
    'LineWidth', 2);

W1_inv = inv(W1z);
W2_inv = inv(W2ss);


w = logspace(-1, 3, 1000);   % 0.1 to 1000 rad/s
bodeValidationPlotForReport( ...
    {S, W1_inv}, ...
    {T, W2_inv}, ...
    {U}, ...
    w, ...
    "Sensitivity Validation", ...
    {"S", "W_1^{-1}"}, ...
    {"T", "W_2^{-1}"}, ...
    {"U"} ...
);
%% 2.3 Saturation U - W3
max_input = 5;
W3 = ss(tf(1/max_input, 1, Ts)); 
[K, CL, gamma] = mixsyn(G_nom, W1z, W3, W2ss);

S = feedback(1, G_nom*K);
T = feedback(G_nom*K, 1);
U = feedback(K,G_nom);

[y_r,t] = step(T); % step response of closed loop system
t_plot = [-Ts; t];
y_r = [y_r(1); y_r];
r_step = ones(size(t, 1), 1);
r_step = [0; r_step];

plotForReport(t_plot, [y_r, r_step], 'Time [s]', 'Output', ["y(t)", "r(t)"], ...
    'LineWidth', 2);

W3_inv = inv(W3);
bodeValidationPlotForReport( ...
    {S, W1_inv}, ...
    {T, W2_inv}, ...
    {U, W3_inv}, ...
    w, ...
    "Sensitivity Validation", ...
    {"S", "W_1^{-1}"}, ...
    {"T", "W_2^{-1}"}, ...
    {"U", "W_3^{-1}"} ...
);

%% Pole zero cancelations
%% Try minreal with tolerance

tol = 1e-3;

K_min_ss  = minreal(K, tol);
K_min_zpk = minreal(zpk(K), tol);
K_min_tf  = minreal(tf(K), tol);

fprintf('Original order: %d\n', order(K));
fprintf('minreal ss order: %d\n', order(K_min_ss));
fprintf('minreal zpk order: %d\n', order(K_min_zpk));
fprintf('minreal tf order: %d\n', order(K_min_tf));


%% Controller order reduction using reducespec

R = reducespec(K, 'balanced');
R = process(R);

% Plot Hankel singular values / approximation error
figure;
view(R);
title('Balanced truncation reduction data for controller K');

% Reduce to selected orders
orders = [1 3 5 10 15 20 25 30];

fprintf('\n%-8s %-10s %-12s %-12s %-12s\n', ...
    'Order', 'Stable', '||W1S||inf', '||W2T||inf', '||W3U||inf');
fprintf('%s\n', repmat('-',1,60));

for r = orders
    K_red = getrom(R, 'Order', r);

    S_red = feedback(1, G_nom*K_red);
    T_red = feedback(G_nom*K_red, 1);
    U_red = feedback(K_red, G_nom);

    nW1S = norm(W1z*S_red, Inf);
    nW2T = norm(W2ss*T_red, Inf);
    nW3U = norm(W3*U_red, Inf);

    stable_all = isstable(S_red) && isstable(T_red) && isstable(U_red);

    fprintf('%-8d %-10d %-12.4f %-12.4f %-12.4f\n', ...
        r, stable_all, nW1S, nW2T, nW3U);
end

%% Performance of reduced order 15

K_red15 = getrom(R, 'Order', 15);

S_red15 = feedback(1, G_nom*K_red15);
T_red15 = feedback(G_nom*K_red15, 1);
U_red15 = feedback(K_red15, G_nom);

% Step response of reduced closed-loop system
[y_r, t] = step(T_red15);
y_r = squeeze(y_r);

% Add artificial point before t = 0 to show reference step
t_plot = [-Ts; t];
y_plot = [y_r(1); y_r];

r_step = [0; ones(length(t), 1)];

plotForReport(t_plot, [y_plot, r_step], ...
    'Time [s]', ...
    'Output', ...
    ["y(t), order '15", "r(t)"], ...
    'LineWidth', 2);

%% Performace nominal models
S_nom = feedback(1, G_nom*K);
T_nom = feedback(G_nom*K, 1);

norm_W1S_nom = norm(W1z*S_nom, Inf);
norm_W2T_nom = norm(W2ss*T_nom, Inf);

stacked_nom = [W1z*S_nom;
               W2ss*T_nom];

norm_stacked_nom = norm(stacked_nom, Inf);

fprintf('Nominal ||[W1S; W2T]||_inf = %.4f\n', norm_stacked_nom);
fprintf('Nominal ||W1S||_inf       = %.4f\n', norm_W1S_nom);
fprintf('Nominal ||W2T||_inf       = %.4f\n', norm_W2T_nom);

models = {parametric_1, parametric_2, parametric_3};

fprintf('\n%-8s %-18s %-14s %-14s\n', ...
    'Model', '||[W1S;W2T]||inf', '||W1S||inf', '||W2T||inf');
fprintf('%s\n', repmat('-',1,60));

for i = 1:length(models)
    Gi = models{i};

    Si = feedback(1, Gi*K);
    Ti = feedback(Gi*K, 1);

    norm_W1S_i = norm(W1z*Si, Inf);
    norm_W2T_i = norm(W2ss*Ti, Inf);

    stacked_i = [W1z*Si;
                 W2ss*Ti];

    norm_stacked_i = norm(stacked_i, Inf);

    fprintf('%-8d %-18.4f %-14.4f %-14.4f\n', ...
        i, norm_stacked_i, norm_W1S_i, norm_W2T_i);
end


%% Functions
function G = getNonParametricModel(y, u, Ts)
    Z = detrend (iddata (y , u , Ts , 'Period', 8191) ) ;
    freqs = ( pi /4096: pi /4096: pi ) / Ts;
    G = spa(Z , 8191 , freqs );
end

function [G_Par, G_derivative] = getParametricModel(y,u, Ts)
    y_derivative = lsim(1 - tf('z', Ts )^(-1),y);
    Z = detrend(iddata(y_derivative, u , Ts , 'Period', 8191)) ;
    z = tf('z', Ts );
    G_derivative = oe(Z , [10 , 10 , 1]);
    alpha = 0.999;
    G_Par = G_derivative / (1 - alpha*z^-1);
    %G_Par = G_derivative / (1 - z ^ -1);
end



%% Helper
function plotForReport(t, y, x_label, y_label, legends, varargin)
% plotForReport - Time series plotting for reports (supports multiple signals)
% legends must match number of signals

    % ---- Input checks ----
    if size(y,1) ~= length(t)
        error('Length of t must match number of rows in y');
    end

    nSignals = size(y,2);

    if nargin < 5 || isempty(legends)
        legends = strings(1,nSignals);
        for i = 1:nSignals
            legends(i) = "Signal " + i;
        end
    end

    if length(legends) ~= nSignals
        error('Number of legends must match number of signals in y');
    end

    % ---- Optional parameters ----
    p = inputParser;
    addParameter(p, 'LineWidth', 1.5);
    addParameter(p, 'Title', '');
    parse(p, varargin{:});

    lw = p.Results.LineWidth;
    title_text = p.Results.Title;
    

    % ---- Plot ----
    figure;
    hold on;
    grid on;

    for i = 1:nSignals
        plot(t, y(:,i), 'LineWidth', lw);
    end

    xlabel(x_label);
    ylabel(y_label);
    legend(legends, 'Location', 'best', 'FontSize', 14);
    title(title_text);
end

function bodeValidationPlotForReport(S_models, T_models, U_models, w, figureName, S_names, T_names, U_names)
% bodeValidationPlotForReport - Magnitude plots for S, T and U validation

    figure('Name', figureName);
    tiledlayout(3,1,'Padding','compact','TileSpacing','compact');

    % -----------------------------
    % Sensitivity function S
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    set(gca, 'XScale', 'log');
    for i = 1:length(S_models)
        mag = squeeze(abs(freqresp(S_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Sensitivity function S');
    legend(S_names, 'Location', 'best', 'FontSize', 12);

    % -----------------------------
    % Complementary sensitivity T
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    set(gca, 'XScale', 'log');
    for i = 1:length(T_models)
        mag = squeeze(abs(freqresp(T_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Complementary sensitivity function T');
    legend(T_names, 'Location', 'best', 'FontSize', 12);

    % -----------------------------
    % Input sensitivity U = KS
    % -----------------------------
    nexttile;
    hold on;
    grid on;
    
    set(gca, 'XScale', 'log');
    for i = 1:length(U_models)
        mag = squeeze(abs(freqresp(U_models{i}, w)));
        semilogx(w, 20*log10(mag), 'LineWidth', 1.4);
    end

    yline(0, '--', '0 dB');
    xlabel('Frequency [rad/s]');
    ylabel('Magnitude [dB]');
    title('Input sensitivity function U');
    legend(U_names, 'Location', 'best', 'FontSize', 12);
end