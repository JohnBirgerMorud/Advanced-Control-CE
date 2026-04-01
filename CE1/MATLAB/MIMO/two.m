%1
A = [-150,   0,   0;
        5, -250,   0;
       -7,   4, -500];
B = [1,  0;
     0,  1;
     1, -1];
C = [2, 0, -1;
     0, 1,  1];
D = zeros(2, 2);

G = ss(A, B, C, D);

% Define ||G(jw)||_F^2 as a function of w (sum over all i,j channels)
G_jw_norm = @(w) arrayfun(@(wk) ...
    norm(squeeze(freqresp(G, wk)), 'fro')^2, w);

% Integrate over the full imaginary axis
norm2_1 = sqrt(1/(2*pi) * integral(G_jw_norm, -inf, inf));

%2
% Solve A*L + L*A' + B*B' = 0 using the Algebraic Riccati Equation solver
% are(A', Q, R) solves  A'*L + L*A + Q - L*R*L = 0
% Setting R=0 reduces it to the Lyapunov equation
L = are(A', zeros(size(A)), B*B');

% Compute the 2-norm from the controllability Gramian
norm2_2 = sqrt(trace(C * L * C'));

%3
norm_ref = norm(G, 2);

error1 = abs(norm_ref - norm2_1);   % Frequency response
error2 = abs(norm_ref - norm2_2);   % State-space / Gramian