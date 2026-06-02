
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
aux3 = [0.5, 200];
aux4 = [0.6, 800];

Pf1 = discretePolesFromWnZeta(aux1(1), aux1(2), Ts);
Pf2 = discretePolesFromWnZeta(aux2(1), aux2(2), Ts);
Pf3 = discretePolesFromWnZeta(aux3(1), aux3(2), Ts);
Pf4 = discretePolesFromWnZeta(aux4(1), aux4(2), Ts);
Pf = conv(Pf1, Pf2);
Pf = conv(Pf, Pf3);
Pf = conv(Pf, Pf4);


% Adjust the controller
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

% Choose T such that tracking and regulation is equal
q = 1;
T = polyval(fliplr(R), q^-1);

CL = tf (conv(T,B),Pcl,Ts,'variable','z^-1');
step(CL);

% Check sensitivity functions
S_yv = tf(conv(A,S), Pcl, Ts, 'Variable', 'z^-1');
S_uv = tf(conv(A,R), Pcl, Ts, 'Variable', 'z^-1');

M = 1/norm(S_yv, inf);
U_inf = norm(S_uv, inf);
U_inf_dB = 20*log10(U_inf);

fprintf("Modulus margin M = %.4f\n", M);
fprintf("||U||_inf = %.4f\n", U_inf);
fprintf("||U||_inf = %.2f dB\n", U_inf_dB);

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

