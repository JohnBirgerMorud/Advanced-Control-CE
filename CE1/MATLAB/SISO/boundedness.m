s = tf('s');
a = 1; b = 2;
G = (s^b - 1) / (s^2 + a*s + 10);

% Check poles for stability (no jw-axis poles)
disp(pole(G));

% Attempt to compute norms
norm2    = norm(G, 2);     % should return Inf (not strictly proper)
norm_inf = norm(G, Inf);   % should return a finite value
