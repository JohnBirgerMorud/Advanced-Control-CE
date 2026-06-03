
%% Load data
data = load("data_position_copy.mat");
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

%% Compute weighting filter - W2 that bounds relative errors
Gmm = stack(1, parametric_1, parametric_2, parametric_3); 
% G_nom = (parametric_1 + parametric_2 + parametric_3) / 3;
G1 = minreal(parametric_1);
G2 = minreal(parametric_2);
G3 = minreal(parametric_3);
G_nom = minreal((G1 + G2 + G3) / 3);
[Gu ,info] = ucover(Gmm, G_nom, N);
W2opt = info.W1opt;
W2ss = info.W1;

%% Manual W1 design and scaling

% s = tf('s');
% 
% k  = 10^(-10/20);   % -10 dB low-frequency gain
% wz = 1;
% wp = 1000;
% 
% W2s = k*(s/wz + 1)/(s/wp + 1);
% W2ss = ss(c2d(W2s, Ts, 'tustin'));

s = tf('s');
Ts = 0.002;

m = 0.5;
wb = 2;
k = 1;
eps = 1e-4;
W1_inv = (k*s + eps)/(m*(s+wb));
W1s = inv(W1_inv);
w = logspace(-1, log10(pi/Ts), 2000);
bodemag(W1s, W2ss, w);

W1z = c2d(W1s, Ts, 'tustin');
W1z = ss(W1z);


%% reduce model
Ts = 0.002;
G_reduced = reduce(G_der2, 5) / (1-tf('z',Ts)^-1);
[B,A] = tfdata(G_reduced,'v');


%% Pole shaping
% dominant closed loop poles
syms zeta;
eqn = exp(-zeta*pi/sqrt(1-zeta^2)) - 0.01 == 0;
zeta_sol = vpasolve(eqn, zeta, [0 1]);
zeta = double(zeta_sol);

T_set = 0.75;
wn = 4/(T_set*zeta);
Pd = discretePolesFromWnZeta(zeta, wn, Ts);

%auxilliary poles
aux1 = [0.1, 351];
aux2 = [0.1, 745];

% more auxilliary poles
aux3 = [0.35, 200];
aux4 = [0.2, 730];

% Works well
% aux1 = [0.1, 351];
% aux2 = [0.1, 745];
% 
% % more auxilliary poles
% aux3 = [0.35, 200];
% aux4 = [0.05, 730];

Pf1 = discretePolesFromWnZeta(aux1(1), aux1(2), Ts);
Pf2 = discretePolesFromWnZeta(aux2(1), aux2(2), Ts);
Pf3 = discretePolesFromWnZeta(aux3(1), aux3(2), Ts);
Pf4 = discretePolesFromWnZeta(aux4(1), aux4(2), Ts);
Pf = conv(Pf1, Pf2);
Pf = conv(Pf, Pf3);
Pf = conv(Pf, Pf4);


%% Adjust the controller
Hs = [];
Hr = [1 1]; % 1 + q^-1
[R, S] = poleplace(A, B, Hr, Hs, Pd, Pf);

% Check functiontol = 1e-3;
Pcl = conv(A,S)+conv(B,R);
Pdes = conv(Pd, Pf);

eps = 1e-03;
Pcl(abs(Pcl) < eps) = 0;
Pdes(abs(Pdes) < eps) = 0;

N = max(length(Pcl), length(Pdes));
Pcl(end+1:N) = 0;
Pdes(end+1:N) = 0;

err = norm(Pcl - Pdes);

%% Choose T such that tracking and regulation is equal
q = 1;
T = polyval(fliplr(R), q^-1);

CL = tf (conv(T,B),Pcl,Ts,'variable','z^-1');
step(CL);

%% Check sensitivity functions
S_yv = tf(conv(A,S), Pcl, Ts, 'Variable', 'z^-1');
S_uv = tf(conv(A,R), Pcl, Ts, 'Variable', 'z^-1');

M = 1/norm(S_yv, inf);
U_inf = norm(S_uv, inf);
U_inf_dB = 20*log10(U_inf);

fprintf("Modulus margin M = %.4f\n", M);
fprintf("||U||_inf = %.4f\n", U_inf);
fprintf("||U||_inf = %.2f dB\n", U_inf_dB);

%% Q-parameterization
[num, den] = tfdata(S_uv, 'v');
[Aq, Bq, Cq, Dq] = tf2ss(num, den);


%% W1
% s = tf('s');
% m = 0.5;
% wb = 2.5;
% k = 0.95;
% eps = 1e-4;
% W1_inv = (k*s + eps)/(m*(s+wb));
% W1s = inv(W1_inv);
% w = logspace(-1, log10(pi/Ts), 2000);
% 
% 
% W1z = c2d(W1s, Ts, 'tustin');
% W1z = ss(W1z);
%% Q-parameterization using bounded real lemma

yalmip('clear')

R0 = R;
S0 = S;

nq = 10;
Q = sdpvar(1,nq+1,'full');

gamma = sdpvar(1);

% Numerators
S_num = polyadd(conv(A,S0), -conv_sdp(conv(A,B),Q));
U_num = polyadd(conv(A,R0),  conv_sdp(conv(A,A),Q));

% Weighted sensitivity W1*S
[numW1, denW1] = tfdata(W1z, 'v');

WS_num = conv_sdp(numW1, S_num);
WS_den = conv(denW1, Pcl);

% U transfer function
U_den = Pcl;

% Convert to controllable canonical form
[Au, Bu, Cu, Du] = canon_qminus_sdp(U_num, U_den);
[As, Bs, Cs, Ds] = canon_qminus_sdp(WS_num, WS_den);

% SDP variables for bounded-real lemma
nu = size(Au,1);
ns = size(As,1);

Pu = sdpvar(nu,nu,'symmetric');
Ps = sdpvar(ns,ns,'symmetric');

epsi = 1e-8;

LMI_U = [Au'*Pu*Au - Pu,     Au'*Pu*Bu,          Cu';
         Bu'*Pu*Au,          Bu'*Pu*Bu - gamma,  Du';
         Cu,                 Du,                -gamma];

LMI_WS = [As'*Ps*As - Ps,    As'*Ps*Bs,          Cs';
          Bs'*Ps*As,         Bs'*Ps*Bs - 1,      Ds';
          Cs,                Ds,                -1];

Constraints = [
    Pu >= epsi*eye(nu), ...
    Ps >= epsi*eye(ns), ...
    LMI_U <= -epsi*eye(size(LMI_U)), ...
    LMI_WS <= -epsi*eye(size(LMI_WS)), ...
    gamma >= 0 ...
];

options = sdpsettings('solver','mosek','verbose',1);
sol = optimize(Constraints, gamma, options);

Q_opt = value(Q);
gamma_opt = value(gamma);

R_opt = polyadd(R0, conv(A,Q_opt));
S_opt = polyadd(S0, -conv(B,Q_opt));

%% Compare and plot
S_yvQ = tf(conv(A,S_opt), Pcl, Ts);
U_yvQ = tf(conv(A,R_opt), Pcl, Ts);

figure;
bodemag(S_yv, S_yvQ);
grid on;
legend('Initial RST','Q-param RST');
title('Output sensitivity');

figure;
bodemag(S_uv, U_yvQ);
grid on;
legend('Initial RST','Q-param RST');
title('Input sensitivity');


%% 
S_yv0 = tf(conv(A,S0), Pcl, Ts);
U_yv0 = tf(conv(A,R0), Pcl, Ts);
T0    = tf(conv(B,R0), Pcl, Ts);

S_yvQ = tf(conv(A,S_opt), Pcl, Ts);
U_yvQ = tf(conv(A,R_opt), Pcl, Ts);
TQ    = tf(conv(B,R_opt), Pcl, Ts);

W2T0 = norm(W2ss*T0, inf);
W2TQ = norm(W2ss*TQ, inf);

rob0 = norm(W2ss*T0, inf);
robQ = norm(W2ss*TQ, inf);


M0 = 1/norm(S_yv0, inf);
MQ = 1/norm(S_yvQ, inf);

U0 = norm(U_yv0, inf);
UQ = norm(U_yvQ, inf);

W1S0 = norm(W1z*S_yv0, inf);
W1SQ = norm(W1z*S_yvQ, inf);

fprintf('Initial ||W2*T||_inf = %.4f\n', W2T0);
fprintf('Q-param ||W2*T||_inf = %.4f\n', W2TQ);

fprintf('Initial ||W1*S||_inf = %.4f\n', W1S0);
fprintf('Q-param ||W1*S||_inf = %.4f\n', W1SQ);

fprintf('Initial ||U||_inf = %.2f dB\n', 20*log10(U0));
fprintf('Q-param ||U||_inf = %.2f dB\n', 20*log10(UQ));

fprintf('Initial modulus margin = %.4f\n', M0);
fprintf('Q-param modulus margin = %.4f\n', MQ);





%%
STR = join(compose('%d', typecast(double(S_opt(:).'), 'int64')), ',');
clipboard('copy', STR{1});

%% Test
w = logspace(log10(1e-3), log10(pi/Ts), 10000);

Tfb_Q = tf(conv(B,R_opt), Pcl, Ts);     % feedback complementary sensitivity
Tref_Q = tf(conv(B,T), Pcl, Ts);        % reference tracking transfer

W2T_mag = squeeze(abs(freqresp(W2ss*Tfb_Q, w)));

[peak, idx] = max(W2T_mag);

fprintf('Peak ||W2*T_feedback|| = %.4f at %.2f rad/s\n', peak, w(idx));
fprintf('dcgain reference transfer = %.8f\n', dcgain(Tref_Q));
fprintf('dcgain feedback T = %.8f\n', dcgain(Tfb_Q));
fprintf('dcgain W2 = %.4f\n', dcgain(W2ss));
fprintf('||W2||_inf = %.4f\n', norm(W2ss, inf));

figure;
semilogx(w, 20*log10(W2T_mag), 'LineWidth', 2); hold on;
yline(0, '--');
grid on;
xlabel('Frequency [rad/s]');
ylabel('|W2*T_{feedback}| [dB]');
title('Robust stability check');


w_peak = 89.63;

W2_peak = abs(freqresp(W2ss, w_peak));
T_peak  = abs(freqresp(TQ, w_peak));

fprintf('|W2| at peak = %.4f = %.2f dB\n', W2_peak, 20*log10(W2_peak));
fprintf('|T|  at peak = %.4f = %.2f dB\n', T_peak, 20*log10(T_peak));
fprintf('|W2*T|       = %.4f = %.2f dB\n', W2_peak*T_peak, 20*log10(W2_peak*T_peak));
fprintf('|W2^-1|      = %.4f = %.2f dB\n', 1/W2_peak, 20*log10(1/W2_peak));

w = logspace(log10(1e-3), log10(pi/Ts), 10000);

rel_1 = minreal((parametric_1 - G_nom)/G_nom);
rel_2 = minreal((parametric_2 - G_nom)/G_nom);
rel_3 = minreal((parametric_3 - G_nom)/G_nom);

rel_1_mag = squeeze(abs(freqresp(rel_1, w)));
rel_2_mag = squeeze(abs(freqresp(rel_2, w)));
rel_3_mag = squeeze(abs(freqresp(rel_3, w)));
W2_mag    = squeeze(abs(freqresp(W2ss, w)));

figure;
loglog(w, rel_1_mag, 'LineWidth', 1.5); hold on;
loglog(w, rel_2_mag, 'LineWidth', 1.5);
loglog(w, rel_3_mag, 'LineWidth', 1.5);
loglog(w, W2_mag, 'k--', 'LineWidth', 2);
grid on;
xlabel('Frequency [rad/s]');
ylabel('Magnitude');
legend('rel_1', 'rel_2', 'rel_3', 'W2');
title('Relative uncertainty and W2 bound');

%% test if poles are same
AS = conv(A,S_opt);
BR = conv(B,R_opt);

N = max([length(AS), length(BR), length(Pcl)]);
AS(end+1:N) = 0;
BR(end+1:N) = 0;

Ptest = Pcl;
Ptest(end+1:N) = 0;

fprintf('error after Q-param = %.2e\n', norm(AS + BR - Ptest));



%% Helpers
function [Ac,Bc,Cc,Dc] = canon_qminus_sdp(num, den)
    % G(q^-1) = (b0 + b1 q^-1 + ... + bm q^-m) /
    %           (1  + a1 q^-1 + ... + an q^-n)
    %
    % If m > n, pad denominator with zeros.
    % This gives a valid non-minimal realization with extra delay states.

    den = reshape(den,1,[]);
    num = reshape(num,1,[]);

    % Normalize denominator
    den0 = den(1);
    den = den / den0;
    num = num / den0;

    % Match orders by padding the shorter polynomial
    N = max(length(num), length(den));

    if length(num) < N
        num(end+1:N) = 0;
    end

    if length(den) < N
        den(end+1:N) = 0;
    end

    n = N - 1;

    a = den(2:end);      % [a1 ... an]
    b0 = num(1);
    b = num(2:end);      % [b1 ... bn]

    Ac = zeros(n,n);
    Ac(1,:) = -a;

    if n > 1
        Ac(2:end,1:end-1) = eye(n-1);
    end

    Bc = zeros(n,1);
    Bc(1) = 1;

    Cc = b - b0*a;
    Dc = b0;
end

function c = conv_sdp(a,b)
    % Convolution where a is numeric and b may contain sdpvar variables

    c = sdpvar(1, length(a) + length(b) - 1, 'full');

    for k = 1:length(c)
        temp = 0;
        for i = 1:length(a)
            j = k - i + 1;
            if j >= 1 && j <= length(b)
                temp = temp + a(i)*b(j);
            end
        end
        c(k) = temp;
    end
end

function c = polyadd(a,b)
    N = max(length(a), length(b));

    a = reshape(a,1,[]);
    b = reshape(b,1,[]);

    if length(a) < N
        a(end+1:N) = 0;
    end
    if length(b) < N
        b(end+1:N) = 0;
    end

    c = a + b;
end

function val = evalPoly(poly, qinv)
    val = 0;
    for i = 1:length(poly)
        val = val + poly(i)*qinv^(i-1);
    end
end


%%
% yalmip('clear')
% n = size(A,1);
% m = size(B,2);
% L = sdpvar(n, n, 'symmetric');
% Y = sdpvar(m, n, 'full');
% Z = sdpvar(m, m,'symmetric');
% 
% obj = trace(C*L*C') + trace(Z);
% epsilon = 1e-06;
% lmi1 = A*L + L*A' - B*Y - Y'*B' + B*B';
% lmi = [
%     L >= epsilon*eye(n), ...
%     lmi1 <= -epsilon*eye(n), ...
%     [Z Y; Y' L] >= epsilon*eye(m+n)
% ];
% 
% options = sdpsettings('solver','mosek');
% 
% sol = optimize(lmi,obj,options);
% 
% Lval = value(L);
% Yval = value(Y);
% 
% K_sdp = Yval / Lval;

%% Get Dicrete Poles from wn and zeta
function P = discretePolesFromWnZeta(zeta, wn, Ts)
    syms s
    pole_cont_eq = s^2 + 2*zeta*wn*s + wn^2 == 0;
    pole_cont = double(solve(pole_cont_eq));
    
    % Get discrete poles
    pole_disc = exp(pole_cont*Ts);
    P = poly(pole_disc);
end

%% Pole placement

function [R,S] = poleplace(A,B, Hr,Hs,P,aux_poles)
    if isempty(Hr)
        Hr = 1;
    end
    
    if isempty(Hs)
        Hs = 1;
    end
    

    P = conv(P, aux_poles);
    A_bar = conv(A, Hs);
    B_bar = conv(B, Hr);

    % nP = length(P) - 1;
    nA = length(A_bar) - 1;
    nB = length(B_bar) - 1;
    nhr = length(Hr)-1;
    nhs = length(Hs)-1;

    nS = nB;
    nR = nA;

    MA = convmtx(A_bar(:), nS);
    MB = convmtx(B_bar(:), nR);
    N = max(size(MA,1), size(MB,1));

    MA(end+1:N, :) = 0;
    MB(end+1:N, :) = 0;
    
    % padding
    p = P(:);
    p(end+1:N,1) = 0;
     
    M = [MA, MB];
    
    x = M \ p;
    S_prime = x(1:nS);
    R_prime = x(nS+1:end);

    S = conv(Hs, S_prime);
    R = conv(Hr, R_prime);
    S = S(:).';
    R = R(:).';
end


%% Functions
function G = getNonParametricModel(y, u, Ts)
    y = y(:);
    u = u(:);
    Z = detrend (iddata (y , u , Ts , 'Period', 8191) ) ;
    freqs = ( pi /4096: pi /4096: pi ) / Ts;
    G = spa(Z , 8191 , freqs );
end

function [G_Par, G_derivative] = getParametricModel(y,u, Ts)
    y = y(:);
    u = u(:);
    y_derivative = lsim(1 - tf('z', Ts )^(-1),y);
    Z = detrend(iddata(y_derivative, u , Ts , 'Period', 8191)) ;
    z = tf('z', Ts );
    G_derivative = oe(Z , [10 , 10 , 1]);
    alpha = 0.999;
    G_Par = G_derivative / (1 - alpha*z^-1);
    %G_Par = G_derivative / (1 - z ^ -1);
end

