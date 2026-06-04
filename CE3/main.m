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


%% W2 from ucover (multiplicative uncertainty)
Gmm = stack(1, parametric_1, parametric_2, parametric_3);
G_nom = (parametric_1 + parametric_2 + parametric_3) / 3;
N = 10;
[~, info] = ucover(Gmm, G_nom, N);
W2opt = info.W1opt;
% W2ss = ss(info.W1);

w = logspace(-1, log10(pi/Ts), 2000);
rel_1 = minreal((parametric_1 - G_nom)/G_nom);
rel_2 = minreal((parametric_2 - G_nom)/G_nom);
rel_3 = minreal((parametric_3 - G_nom)/G_nom);
rel_max = max([ ...
    squeeze(abs(freqresp(rel_1, w))), ...
    squeeze(abs(freqresp(rel_2, w))), ...
    squeeze(abs(freqresp(rel_3, w)))], [], 2);

W2_mag = squeeze(abs(freqresp(W2opt, w)));
scale = 1.1 * max(1, max(rel_max ./ W2_mag(:)));
W2ss = scale * W2ss;
fprintf('W2 order=%d, scale=%.4f, max violation=%.4e\n', N, scale, ...
    max(rel_max - squeeze(abs(freqresp(W2ss, w)))));

figure;
bodemag(rel_1, rel_2, rel_3, W2opt, w);
grid on;
legend('rel 1', 'rel 2', 'rel 3', 'W_2');
title('Multiplicative uncertainty bound');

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
eps_w1 = 1e-4;
W1_inv = (k*s + eps_w1)/(m*(s+wb));
W1s = inv(W1_inv);
w = logspace(-1, log10(pi/Ts), 2000);
bodemag(W1s, W2ss, w);

W1z = c2d(W1s, Ts, 'tustin');
W1z = ss(W1z);

figure;
bodemag(W1z, W2ss, w);
grid on;
legend('W_1', 'W_2');
title('Necessary condition for robust performance');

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

%% Filters
w = logspace(-1, log10(pi/Ts), 2000);
s = tf('s');
Ts = 0.002;

m = 0.5;
wb = 5;
k = 0.95;
eps = 1e-4;
W1_inv = (k*s + eps)/(m*(s+wb));
W1s = inv(W1_inv);
w = logspace(-1, log10(pi/Ts), 2000);
% bodemag(W1s, W2ss, w);

W1z = c2d(W1s, Ts, 'tustin');
W1z = ss(W1z);

%% 2.4 Data-driven controller design
if ~exist('Ts', 'var'), Ts = 0.002; end
addpath('datadriven');
yalmip('clear');

omegas = unique([
    logspace(log10(0.04), log10(pi/Ts), 200), ...
    linspace(300, 400, 101), ...
    linspace(100, 1000, 101)
])';

s = tf('s');
wb_dd = 5.0;
W1_inv_dd = (0.95*s + 1e-4) / (0.5*(s + wb_dd));
% W1_inv_dd = (0.95*s + 1e-2) / (0.5*(s + wb_dd));
W1_dd = ss(c2d(inv(W1_inv_dd), Ts, 'tustin'));
% W1_dd = W1z;

W2s_dd = 10^(-10/20) * (s + 1) / (s/1000 + 1);
W2_dd = ss(c2d(W2s_dd, Ts, 'tustin'));
% W2_dd = ss(W2opt);

w_dd = logspace(-1, log10(pi/Ts), 2000);
rel_max_dd = max([ ...
    squeeze(abs(freqresp(rel_1, w_dd))), ...
    squeeze(abs(freqresp(rel_2, w_dd))), ...
    squeeze(abs(freqresp(rel_3, w_dd)))], [], 2);
W2_dd = 1.0 * max(rel_max_dd ./ squeeze(abs(freqresp(W2_dd, w_dd)))) * W2_dd;

K_init = tf(0.1, 1, Ts);
if any(abs(pole(feedback(G_nom * K_init, 1))) >= 1)
    for k_gain = [0.05, 0.02, 0.01, 0.005, 0.001]
        K_try = tf(k_gain, 1, Ts);
        if all(abs(pole(feedback(G_nom * K_try, 1))) < 1)
            K_init = K_try;
            break;
        end
    end
end

%%
w_fit = logspace(log10(1e-3), log10(300), 1000);

W2opt_fitdata = interp(W2opt, w_fit);
Nw2 = 6;
W2_dd = fitfrd(W2opt_fitdata, Nw2, 0);
W2_dd = ss(W2_dd);

%% 2.4.1 Multiplicative uncertainty
% G = [W1_dd, -W1_dd*G_nom; 
%     tf(1, 1, Ts), -G_nom];
ctr_order = 5;
ny = 1;
nu = 1;

G_S = [W1_dd, -W1_dd*G_nom; 
    1, -G_nom];

G_T = [ 0,      W2_dd*G_nom;
        eye(ny),      -G_nom  ];

% G_mix = [
%     W1_dd,        -W1_dd*G_nom;
%     0,        W2_dd*G_nom;
%     1,        -G_nom
% ];

% P_perf = mktito([W1_dd, -W1_dd*G_nom; tf(1, 1, Ts), -G_nom], 1, 1);
% P_rs   = mktito([tf(0, 1, Ts), W2_dd*G_nom; tf(1, 1, Ts), -G_nom], 1, 1);
H_S = mktito(G_S, ny, nu);
H_T = mktito(G_T, ny, nu);
% H_mix = mktito(G_mix, ny, nu);

yalmip('clear');
Kobj = datadriven.Controller.SS(ctr_order, ny, nu, Ts);
Kobj.setinitial(K_init);
syn = Synthesiser(Kobj);

% syn.add_Hinf_objective(H_mix, omegas);
syn.add_Hinf_objective(H_S, omegas);
syn.add_Hinf_constraint(H_T, omegas);
syn.ensure_controller_stability(omegas);
K_dd_mult = syn.synthesise.Controller;

%%
S_dd_mult = feedback(1, G_nom*K_dd_mult);
T_dd_mult = feedback(G_nom*K_dd_mult, 1);
U_dd_mult = feedback(K_dd_mult, G_nom);
[y_mult_chk, ~] = step(T_dd_mult, 5);
fprintf('2.4.1 order=%d, step_end=%.4f, ||W2*T||=%.4f\n', ...
order(K_dd_mult), y_mult_chk(end), norm(W2_dd*T_dd_mult, inf));

[y_mult, t_mult] = step(T_dd_mult, 50);
plotForReport([-Ts; t_mult], [[y_mult(1); y_mult], [0; ones(length(t_mult), 1)]], ...
    'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2);

w_plot = logspace(log10(0.4), log10(pi/Ts), 500);
bodeValidationPlotForReport( ...
    {S_dd_mult, inv(W1_dd)}, {T_dd_mult, inv(W2_dd)}, {U_dd_mult}, w_plot, ...
    '2.4.1 Validation', {'S', 'W_1^{-1}'}, {'T', 'W_2^{-1}'}, {'U'} ...
);

%% 2.4.2 Multimodel uncertainty
% wb_dd_mm = 2;
% W1_dd_mm = ss(c2d(inv((s) / ((s + wb_dd_mm))), Ts, 'tustin'));

wb_dd_mm = 10.0;
eps_W1_mm = 1e-3;

W1_inv_dd_mm = (s + eps_W1_mm) / (0.2*(s + wb_dd_mm));
W1_dd_mm = ss(c2d(inv(W1_inv_dd_mm), Ts, 'tustin'));

P_mm = stack(1, ...
    mktito([W1_dd_mm, -W1_dd_mm*parametric_1; ...
            1,          -parametric_1], 1, 1), ...
    ...
    mktito([W1_dd_mm, -W1_dd_mm*parametric_2; ...
            1,          -parametric_2], 1, 1), ...
    ...
    mktito([W1_dd_mm, -W1_dd_mm*parametric_3; ...
            1,          -parametric_3], 1, 1));

yalmip('clear');
Kobj = datadriven.Controller.SS(4, 1, 1, Ts);
Kobj.setinitial(K_init);
syn = Synthesiser(Kobj);
syn.add_Hinf_objective(P_mm, omegas)
% syn.add_Hinf_constraint(P_mm, omegas);
syn.ensure_controller_stability(omegas);
K_dd_mm = syn.synthesise.Controller;

%% Transfer to RST
%% Convert state-space controller K_dd_mm to RST

tol = 1e-9;

% Convert controller to transfer function
K_tf = minreal(tf(K_dd_mm), tol);

% Get numerator/denominator
[R, S] = tfdata(K_tf, 'v');

% Pad numerator if needed so coefficients correspond to q^-1 powers
if length(R) < length(S)
    R = [zeros(1, length(S)-length(R)), R];
end

% Normalize so S(1) = 1
R = R / S(1);
S = S / S(1);
T = sum(R);

% Clean tiny numerical coefficients
R(abs(R) < tol) = 0;
S(abs(S) < tol) = 0;

% Build equivalent RST feedback controller
K_rst = tf(R, S, Ts, 'variable', 'z^-1');

disp('R polynomial:');
disp(R);

disp('S polynomial:');
disp(S);

disp('Check K_rst:');
disp(K_rst);

%%
%% Test RST step response

tol = 1e-9;

G_reduced = reduce(G_der2, 5) / (1-tf('z',Ts)^-1);
[B,A] = tfdata(G_reduced,'v');

% Make sure all polynomials are row vectors
A = A(:).';
B = B(:).';
R = R(:).';
S = S(:).';

% Clean tiny numerical values
A(abs(A) < tol) = 0;
B(abs(B) < tol) = 0;
R(abs(R) < tol) = 0;
S(abs(S) < tol) = 0;

% Closed-loop characteristic polynomial
Pcl = conv(A,S) + conv(B,R);
CL = tf (conv(T,B),Pcl,Ts,'variable','z^-1');
step(CL);

% Print info
info_rst = stepinfo(CL);

fprintf('dcgain(CL_rst) = %.8f\n', dcgain(CL));
fprintf('Settling time = %.4f s\n', info_rst.SettlingTime);
fprintf('Overshoot = %.2f %%\n', info_rst.Overshoot);
fprintf('Rise time = %.4f s\n', info_rst.RiseTime);

% Check closed-loop poles
poles_rst = pole(CL);

fprintf('\nMax closed-loop pole magnitude = %.6f\n', max(abs(poles_rst)));

if all(abs(poles_rst) < 1)
    fprintf('RST closed loop is stable.\n');
else
    fprintf('RST closed loop is NOT stable.\n');
end

%% 
STR = join(compose('%d', typecast(double(R(:).'), 'int64')), ',');
clipboard('copy', STR{1});

%%
models = {parametric_1, parametric_2, parametric_3};
names  = {'Model 1', 'Model 2', 'Model 3'};

W1S_vals = zeros(3,1);
settling_vals = zeros(3,1);
overshoot_vals = zeros(3,1);
dcgain_vals = zeros(3,1);
stable_vals = false(3,1);

figure; hold on;
modulus_vals = zeros(3,1);

for i = 1:3
    Gi = models{i};

    Si = minreal(feedback(1, Gi*K_dd_mm));
    Ti = minreal(feedback(Gi*K_dd_mm, 1));
    Ui = minreal(feedback(K_dd_mm, Gi));

    % Stability check
    stable_vals(i) = all(abs(pole(Ti)) < 1);

    % Robust performance check
    W1S_vals(i) = norm(W1_dd_mm*Si, inf);

    % Modulus margin
    modulus_vals(i) = 1 / norm(Si, inf);

    % Step response information
    info_i = stepinfo(Ti);
    settling_vals(i) = info_i.SettlingTime;
    overshoot_vals(i) = info_i.Overshoot;
    dcgain_vals(i) = dcgain(Ti);

    % Plot step
    step(Ti, 5);

    fprintf('\n%s:\n', names{i});
    fprintf('  Stable: %d\n', stable_vals(i));
    fprintf('  ||W1*S||_inf = %.4f\n', W1S_vals(i));
    fprintf('  Modulus margin = %.4f\n', modulus_vals(i));
    fprintf('  Settling time = %.4f s\n', settling_vals(i));
    fprintf('  Overshoot = %.2f %%\n', overshoot_vals(i));
    fprintf('  dcgain(T) = %.4f\n', dcgain_vals(i));
    fprintf('  ||U||_inf = %.2f dB\n', 20*log10(norm(Ui, inf)));
end

grid on;
legend(names);
title('Multimodel closed-loop step responses');
xlabel('Time [s]');
ylabel('Output');


%%
G_tf = minreal(tf(G_nom));
G_tf.Variable = 'z^-1';
K_tf = minreal(tf(K_dd_mm));
K_tf.Variable = 'z^-1';

S_dd_mm = feedback(1, G_nom*K_dd_mm);
T_dd_mm = feedback(G_nom*K_dd_mm, 1);
U_dd_mm = feedback(K_dd_mm, G_nom);
[y_mm_chk, ~] = step(T_dd_mm, 5);
fprintf('2.4.2 order=%d, step_end=%.4f\n', order(K_dd_mm), y_mm_chk(end));

T_mm1 = feedback(parametric_1 * K_dd_mm, 1);
T_mm2 = feedback(parametric_2 * K_dd_mm, 1);
T_mm3 = feedback(parametric_3 * K_dd_mm, 1);
[y1_mm, t_mm] = step(T_mm1, 5);
[y2_mm, ~] = step(T_mm2, 5);
[y3_mm, ~] = step(T_mm3, 5);
plotForReport(t_mm, [y1_mm, y2_mm, y3_mm, ones(size(t_mm))], ...
    'Time [s]', 'Output', ["Plant 1", "Plant 2", "Plant 3", "r(t)"], 'LineWidth', 2);

[y_mm, ~] = step(T_dd_mm, 5);
plotForReport([-Ts; t_mm], [[y_mm(1); y_mm], [0; ones(length(t_mm), 1)]], ...
    'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2);

bodeValidationPlotForReport( ...
    {S_dd_mm, inv(W1_dd_mm)}, {T_dd_mm}, {U_dd_mm}, w_plot, ...
    '2.4.2 Validation', {'S', 'W_1^{-1}'}, {'T'}, {'U'} ...
);


%% 3.1 RST Controller
z = tf('z', Ts);
G_reduced = reduce(G_der2, 5) / (1 - z^-1);
[B, A] = tfdata(G_reduced, 'v');
A = A(:)'; B = B(:)';
if abs(A(1)) > 1e-10, B = B/A(1); A = A/A(1); end

OS = 0.01;
zeta = -log(OS) / sqrt(pi^2 + log(OS)^2);
wn = 4 / (0.75 * zeta);
pole_specs = [zeta, wn; 0.1, 351; 0.1, 745; 0.5, 200; 0.6, 800];
P = 1;
for k = 1:size(pole_specs, 1)
    sk = -pole_specs(k,1)*pole_specs(k,2) + 1i*pole_specs(k,2)*sqrt(1 - pole_specs(k,1)^2);
    zk = exp([sk, conj(sk)]*Ts);
    P = conv(P, conv([1, -1/zk(1)], [1, -1/zk(2)]));
end
P = real(P);

Hr = [1, 1]; Hs = 1;
A_bar = conv(A, Hs); B_bar = conv(B, Hr);
nS = length(B_bar) - 1; nR = length(A_bar) - 1;
MA = convmtx(A_bar(:), nS);
MB = convmtx(B_bar(:), nR);
N = max(size(MA, 1), size(MB, 1));
MA(end+1:N, :) = 0; MB(end+1:N, :) = 0;
p = P(:); p(end+1:N, 1) = 0;
x = [MA, MB] \ p;
S_rst = real(conv(Hs, x(1:nS)'));
R_rst = real(conv(Hr, x(nS+1:end)'));
P_ach = conv(A, S_rst) + conv(B, R_rst);

CL_rst = minreal(tf(conv(sum(R_rst), B), P_ach, Ts, 'Variable', 'z^-1'));
info_rst = stepinfo(CL_rst);
S_rst_tf = tf(conv(A, S_rst), P_ach, Ts, 'Variable', 'z^-1');
U_rst = tf(conv(A, R_rst), P_ach, Ts, 'Variable', 'z^-1');
fprintf('3.1: OS=%.1f%%, Ts=%.3fs, Mm=%.3f, ||U||=%.1fdB\n', ...
    info_rst.Overshoot, info_rst.SettlingTime, 1/norm(S_rst_tf, inf), 20*log10(norm(U_rst, inf)));

[y_rst, t_rst] = step(CL_rst);
plotForReport(t_rst, [y_rst, ones(size(t_rst))], 'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2);
w_rst = logspace(-1, log10(pi/Ts), 500);
bodeValidationPlotForReport({S_rst_tf}, {CL_rst}, {U_rst}, w_rst, ...
    '3.1 RST validation', {'S'}, {'T'}, {'U'});


%% 3.2 RST with Q-parameterisation
R0 = R_rst; S0 = S_rst; P_cl = real(P_ach(:)');
W1_rst = W1z; nQ = 6;
w_q = logspace(-1, log10(pi/Ts), 120);
opts_q = optimset('Display', 'off', 'MaxIter', 350, 'MaxFunEvals', 2500);
q0 = zeros(1, nQ + 1);
pen = 1e8;
q_opt = fminsearch(@(q) ...
    max(abs(freqresp(tf(conv(A, [R0, zeros(1, max(0, length(conv(A, q)) - length(R0)))] + ...
    [conv(A, q), zeros(1, max(0, length(R0) - length(conv(A, q))))]), P_cl, Ts, 'Variable', 'z^-1'), w_q))) + ...
    pen*max(0, max(abs(freqresp(W1_rst*tf(conv(A, [S0, zeros(1, max(0, length(conv(B, q)) - length(S0)))] - ...
    [conv(B, q), zeros(1, max(0, length(S0) - length(conv(B, q))))]), P_cl, Ts, 'Variable', 'z^-1'), w_q))) - 1)^2, ...
    q0, opts_q);

R_q = real([R0, zeros(1, max(0, length(conv(A, q_opt)) - length(R0)))] + ...
    [conv(A, q_opt), zeros(1, max(0, length(R0) - length(conv(A, q_opt))))]);
S_q = real([S0, zeros(1, max(0, length(conv(B, q_opt)) - length(S0)))] - ...
    [conv(B, q_opt), zeros(1, max(0, length(S0) - length(conv(B, q_opt))))]);

S_q_tf = tf(conv(A, S_q), P_cl, Ts, 'Variable', 'z^-1');
U_q = tf(conv(A, R_q), P_cl, Ts, 'Variable', 'z^-1');
CL_q = minreal(tf(conv(sum(R_q), B), P_cl, Ts, 'Variable', 'z^-1'));
info_q = stepinfo(CL_q);
fprintf('3.2: ||U||=%.1fdB, ||W1*S||=%.3f, Mm=%.3f, Ts=%.3fs\n', ...
    20*log10(norm(U_q, inf)), norm(W1_rst*S_q_tf, inf), 1/norm(S_q_tf, inf), info_q.SettlingTime);

[y_q, t_q] = step(CL_q);
plotForReport(t_q, [y_q, ones(size(t_q))], 'Time [s]', 'Output', ["y(t)", "r(t)"], 'LineWidth', 2);
bodeValidationPlotForReport( ...
    {S_rst_tf, S_q_tf}, {CL_rst, CL_q}, {U_rst, U_q}, w_rst, ...
    '3.2 RST comparison', {'S init', 'S Q'}, {'T init', 'T Q'}, {'U init', 'U Q'});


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
    % alpha = 0.999;
    % G_Par = G_derivative / (1 - alpha*z^-1);
    G_Par = G_derivative / (1 - z ^ -1);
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