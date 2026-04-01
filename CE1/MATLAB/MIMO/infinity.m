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

%1
% Evaluate frequency response over a dense grid
w = logspace(-2, 4, 1e6);       % 1e6 points from 0.01 to 10000 rad/s
H = freqresp(G, w);             % H is (ny x nu x length(w))

% Take the largest singular value at each frequency point
sv_max = zeros(1, length(w));
for k = 1:length(w)
    sv_max(k) = max(svd(squeeze(H(:,:,k))));
end

% Infinity-norm is the peak singular value
norm_inf_1 = max(sv_max);

% Plot the largest singular value vs frequency
figure;
semilogx(w, sv_max, 'b', 'LineWidth', 1.5);
ylabel('Largest singular value');
xlabel('Frequency (rad/s)');
title('Frequency Response of G: largest singular value');
legend('$\overline{\sigma}(G(j\omega))$', 'Interpreter', 'latex');
grid on;

%2
[A, B, C, D] = ssdata(G);

% Bisection bounds
gam_min = 0;
gam_max = 10;
tol     = 1e-8;

while (gam_max - gam_min) > tol
    gam_mid = (gam_min + gam_max) / 2;

    % Build the Hamiltonian matrix (simplified for D=0)
    H_gam = [ A,              (1/gam_mid^2) * (B*B'); ...
             -C'*C,           -A'                   ];

    % Check for imaginary-axis eigenvalues
    eig_H = eig(H_gam);
    if any(abs(real(eig_H)) < 1e-8)
        % Hamiltonian has jw-axis eigenvalues: gamma is too small
        gam_min = gam_mid;
    else
        % No jw-axis eigenvalues: gamma is a valid upper bound
        gam_max = gam_mid;
    end
end

norm_inf_2 = gam_max;


%3
norm_ref_inf = norm(G, Inf);

error_inf_1 = abs(norm_ref_inf - norm_inf_1);   % Frequency response
error_inf_2 = abs(norm_ref_inf - norm_inf_2);   % Bounded real lemma
pct_error_inf_1 = (error_inf_1 / norm_ref_inf) * 100;
pct_error_inf_2 = (error_inf_2 / norm_ref_inf) * 100;