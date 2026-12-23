%% Módulo 1: Simulador de cinética enzimática (ode45) -> synthetic_kinetics.csv
clear; clc; close all;

% 1. Parámetros cinéticos
k1   = 0.5;   % [1/(mM*s)]
km1  = 0.1;   % [1/s]
kcat = 0.2;   % [1/s]

% 2. Condiciones iniciales
E0  = 1.0;    % Enzima libre inicial [mM]
ES0 = 0.0;
P0  = 0.0;

% Rango de concentraciones iniciales de sustrato [mM]
S_values = [0.2, 0.5, 1.0, 2.0, 3.5, 5.0, 8.0, 12.0, 16.0, 20.0];
v0_values = zeros(size(S_values));

% 3. Simulación para cada [S]0 y estimación de la velocidad inicial v0
tspan = linspace(0, 10, 200);
rng(42); % Semilla fija para reproducibilidad

for i = 1:length(S_values)
    S0 = S_values(i);
    y0 = [S0; E0; ES0; P0];
    [t, y] = ode45(@(t, y) michaelis_menten_ode(t, y, k1, km1, kcat), tspan, y0);
    P = y(:, 4);

    idx = (t >= 0.5) & (t <= 2.5);
    p = polyfit(t(idx), P(idx), 1);
    v0_values(i) = p(1);
end

% Ruido experimental leve (~3%)
ruido = 1 + 0.03 * randn(size(v0_values));
v0_exp = max(v0_values .* ruido, 0);

% 4. Exportar tabla Sustrato vs Velocidad a data/synthetic_kinetics.csv
tabla = table(S_values', v0_exp', 'VariableNames', {'Sustrato', 'Velocidad'});
ruta_salida = fullfile('..', 'data', 'synthetic_kinetics.csv');
writetable(tabla, ruta_salida);
fprintf('Archivo exportado en: %s\n', ruta_salida);

% 5. Verificación visual rápida
figure;
plot(S_values, v0_exp, 'o-', 'LineWidth', 1.6, 'MarkerFaceColor', [0.1 0.45 0.7]);
grid on;
xlabel('Sustrato [S]_0 (mM)');
ylabel('Velocidad inicial v_0 (mM/s)');
title('Datos cinéticos sintéticos generados con MATLAB');

%% Sistema de EDOs de Michaelis-Menten
function dydt = michaelis_menten_ode(~, y, k1, km1, kcat)
    S  = y(1);
    E  = y(2);
    ES = y(3);

    dSdt  = -k1 * E * S + km1 * ES;
    dEdt  = -k1 * E * S + (km1 + kcat) * ES;
    dESdt =  k1 * E * S - (km1 + kcat) * ES;
    dPdt  =  kcat * ES;

    dydt = [dSdt; dEdt; dESdt; dPdt];
end
