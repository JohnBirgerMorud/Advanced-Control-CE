% 1
s = tf('s');
a = 1; b = 1;
G = (s^b - 1) / (s^2 + a*s + 10);

% Evaluate frequency response over a dense grid
w = logspace(-2, 3, 1e6);        % 1e6 points from 0.01 to 1000 rad/s
H = squeeze(freqresp(G, w));     % complex frequency response G(jw)

% Infinity-norm approximated as the peak magnitude
norm_inf_1 = max(abs(H));

% Plot the magnitude response
figure;
semilogx(w, 20*log10(abs(H)), 'b', 'LineWidth', 1.5);
xlabel('Frequency (rad/s)');
ylabel('Magnitude (dB)');
title('Frequency Response Magnitude of G(j\omega)');
legend('|G(j\omega)|');
grid on;

% 2
[A, B, C, D] = ssdata(G);
n = size(A, 1);

% Bisection bounds: gamma_min must be below the true norm,
% gamma_max must be above it
gam_min = 0;
gam_max = 10;
tol     = 1e-8;

while (gam_max - gam_min) > tol
    gam_mid = (gam_min + gam_max) / 2;

    % Build the Hamiltonian matrix for the current gamma
    H_gam = [A,                      (1/gam_mid^2) * (B*B'); ...
             -C'*C,                  -A'           ];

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