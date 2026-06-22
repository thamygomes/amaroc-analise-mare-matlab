clear all; close all; clc

Ano = Cananeia2020.Ano;
Mes = Cananeia2020.Mes;
Dia = Cananeia2020.Dia;
Hora = Cananeia2020.Hora;
NivelMar = Cananeia2020.NivelMar;
tempo = Ano + (Mes-1)/12 + (Dia-1)/365.25 + Hora/(365.25*24);

%% 1
media = mean(NivelMar);
dp = std(NivelMar);
mediana = median(NivelMar);
moda = mode(NivelMar);
minimo = min(NivelMar);
maximo = max(NivelMar);
curtose_val = kurtosis(NivelMar);
assimetria_val = skewness(NivelMar);

fprintf('=== ESTATÍSTICAS BÁSICAS ===\n');
fprintf('Média: %.4f m\n', media);
fprintf('Desvio Padrão: %.4f m\n', dp);
fprintf('Mediana: %.4f m\n', mediana);
fprintf('Moda: %.4f m\n', moda);
fprintf('Mínimo: %.4f m\n', minimo);
fprintf('Máximo: %.4f m\n', maximo);
fprintf('Curtose: %.4f\n', curtose_val);
fprintf('Assimetria: %.4f\n', assimetria_val);

%% 2
decim = max(1, round(length(tempo)/5000));
t_plot = tempo(1:decim:end);
nivel_plot = NivelMar(1:decim:end);

coef = polyfit(tempo, NivelMar, 1);
tendencia = polyval(coef, tempo);
tend_plot = tendencia(1:decim:end);
taxa_mm_ano = coef(1)*1000;

figure('Name', 'Série Temporal', 'Position', [100 100 900 500]);
plot(t_plot, nivel_plot, 'b-', 'LineWidth', 0.5); hold on;
plot(t_plot, tend_plot, 'r-', 'LineWidth', 2);
yline(media, 'k--', 'LineWidth', 1.5);

yline(media+dp, 'g--', 'LineWidth', 1);
yline(media-dp, 'g--', 'LineWidth', 1);
yline(media+2*dp, 'm--', 'LineWidth', 0.8);
yline(media-2*dp, 'm--', 'LineWidth', 0.8);
yline(media+3*dp, 'c--', 'LineWidth', 0.5);
yline(media-3*dp, 'c--', 'LineWidth', 0.5);

xlabel('Ano'); ylabel('Nível do mar (m)');
title('Série Temporal com Tendência e Faixas de Desvio');
legend('Dados', sprintf('Tendência (%.2f mm/ano)', taxa_mm_ano), 'Média', ...
       '±1σ', '', '±2σ', '', '±3σ', '', 'Location', 'best');
grid on; hold off;

fprintf('\nTaxa de variação: %.2f mm/ano\n', taxa_mm_ano);

%% 3
[n, edges] = histcounts(NivelMar, 'Normalization', 'count');
max_obs_classe = max(n);
percentis = prctile(NivelMar, [10, 25, 75, 90]);

figure('Name', 'Histograma', 'Position', [150 150 800 500]);
histogram(NivelMar, 25, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k');
xlabel('Nível do mar (m)'); ylabel('Frequência');
title('Histograma dos Dados');
grid on; hold on;
cores = {'r','g','m','c'};
nomes_perc = {'10º','25º','75º','90º'};
for i = 1:4
    xline(percentis(i), 'Color', cores{i}, 'LineWidth', 2, ...
        'DisplayName', sprintf('%s percentil = %.3f m', nomes_perc{i}, percentis(i)));
end
legend('Location', 'best');

fprintf('\n=== HISTOGRAMA ===\n');
fprintf('Máximo nº de observações numa classe: %d\n', max_obs_classe);
fprintf('10º percentil: %.4f m\n', percentis(1));
fprintf('25º percentil: %.4f m\n', percentis(2));
fprintf('75º percentil: %.4f m\n', percentis(3));
fprintf('90º percentil: %.4f m\n', percentis(4));

%% 4
params_ev = evfit(NivelMar);
mu_ev = params_ev(1); beta_ev = params_ev(2);
x_vals = linspace(minimo-0.1, maximo+0.1, 500);
pdf_norm = normpdf(x_vals, media, dp);
pdf_gumbel = evpdf(x_vals, mu_ev, beta_ev);

figure('Name', 'Densidades', 'Position', [200 200 800 500]);
plot(x_vals, pdf_norm, 'b-', 'LineWidth', 2); hold on;
plot(x_vals, pdf_gumbel, 'r-', 'LineWidth', 2);
xlabel('Nível do mar (m)'); ylabel('Densidade de probabilidade');
title('Funções Densidade de Probabilidade');
legend('Normal', 'Gumbel (Valor Extremo)', 'Location', 'best');
grid on;

limiares = [media+dp, percentis(4), media-dp];
nomes_prob = {'P(X > média+σ)', 'P(X > 90º percentil)', 'P(X < média-σ)'};
fprintf('\n=== PROBABILIDADES ===\n');
for i = 1:3
    if i == 3
        p_norm = normcdf(limiares(i), media, dp);
        p_gumbel = evcdf(limiares(i), mu_ev, beta_ev);
    else
        p_norm = 1 - normcdf(limiares(i), media, dp);
        p_gumbel = 1 - evcdf(limiares(i), mu_ev, beta_ev);
    end
    fprintf('%s:\n  Normal: %.6f\n  Gumbel: %.6f\n', nomes_prob{i}, p_norm, p_gumbel);
end

%% 5
Fs = 1 / mean(diff(tempo));
n = length(NivelMar);
Y = fft(NivelMar - media);
P2 = abs(Y/n);
P1 = P2(1:floor(n/2)+1);
P1(2:end-1) = 2*P1(2:end-1);
freq = Fs*(0:(n/2))/n;
omega = 2*pi*freq;
periodo = 1./freq; periodo(1) = NaN;

[~, idx] = sort(P1(2:end), 'descend');
idx_5 = idx(1:5) + 1;
fprintf('\n=== ANÁLISE DE FOURIER (5 maiores amplitudes) ===\n');
fprintf('Amplitude (m)   ω (rad/ano)   Período (anos)   Interpretação\n');
for i = 1:5
    amp = P1(idx_5(i));
    w = omega(idx_5(i));
    T = periodo(idx_5(i));
    if T > 0.8 && T < 1.2
        interp = 'Anual (sazonal)';
    elseif T > 0.4 && T < 0.6
        interp = 'Semestral';
    elseif T > 1.5
        interp = 'Interanual';
    else
        interp = 'Outras';
    end
    fprintf('%-12.6f   %-10.4f   %-12.2f   %s\n', amp, w, T, interp);
end

figure('Name', 'Espectro de Fourier', 'Position', [250 250 800 400]);
stem(freq(2:100), P1(2:100), 'b', 'Marker', 'none', 'LineWidth', 1);
xlabel('Frequência (ciclos/ano)'); ylabel('Amplitude (m)');
title('Espectro de Amplitudes (primeiras 100 frequências)');
grid on;

%% 6
media_mensal = zeros(12,1);
std_mensal = zeros(12,1);
for i = 1:12
    dados_mes = NivelMar(Mes == i);
    if isempty(dados_mes)
        media_mensal(i) = NaN; std_mensal(i) = NaN;
    else
        media_mensal(i) = mean(dados_mes);
        std_mensal(i) = std(dados_mes);
    end
end

tabela_mensal = table((1:12)', media_mensal, std_mensal, ...
    'VariableNames', {'Mes','Media_m','DesvioPadrao_m'});
disp('=== MÉDIAS MENSAIS E DESVIOS ===');
disp(tabela_mensal);

[maior_media, idx_maior] = max(media_mensal);
[menor_media, idx_menor] = min(media_mensal);
[maior_std, idx_std] = max(std_mensal);
fprintf('Mês com maior média mensal: %d (%.4f m)\n', idx_maior, maior_media);
fprintf('Mês com menor média mensal: %d (%.4f m)\n', idx_menor, menor_media);
fprintf('Mês com maior variabilidade: %d (%.4f m)\n', idx_std, maior_std);

figure('Name', 'Médias Mensais', 'Position', [300 300 800 450]);
bar(media_mensal, 'FaceColor', [0.2 0.6 0.8]);
hold on;
errorbar(1:12, media_mensal, std_mensal, 'k.', 'LineWidth', 1.5, 'CapSize', 10);
xlabel('Mês'); ylabel('Nível do mar (m)');
title('Médias Mensais com Desvio Padrão');
xticks(1:12); grid on;

%% 7
Ano_ub = Ubatuba2020.Ano;
Mes_ub = Ubatuba2020.Mes;
Dia_ub = Ubatuba2020.Dia;
Hora_ub = Ubatuba2020.Hora;
NivelMar_ub = Ubatuba2020.NivelMar;

valid_ub = ~isnan(NivelMar_ub);
Ano_ub = Ano_ub(valid_ub);
Mes_ub = Mes_ub(valid_ub);
Dia_ub = Dia_ub(valid_ub);
Hora_ub = Hora_ub(valid_ub);
NivelMar_ub = NivelMar_ub(valid_ub);

tempo_ub = Ano_ub + (Mes_ub-1)/12 + (Dia_ub-1)/365.25 + Hora_ub/(365.25*24);

media_ub = mean(NivelMar_ub);
dp_ub = std(NivelMar_ub);
mediana_ub = median(NivelMar_ub);
moda_ub = mode(NivelMar_ub);
minimo_ub = min(NivelMar_ub);
maximo_ub = max(NivelMar_ub);
curtose_val_ub = kurtosis(NivelMar_ub);
assimetria_val_ub = skewness(NivelMar_ub);

fprintf('\n=== (7) ESTATÍSTICAS BÁSICAS – UBATUBA ===\n');
fprintf('Média: %.4f m\n', media_ub);
fprintf('Desvio Padrão: %.4f m\n', dp_ub);
fprintf('Mediana: %.4f m\n', mediana_ub);
fprintf('Moda: %.4f m\n', moda_ub);
fprintf('Mínimo: %.4f m\n', minimo_ub);
fprintf('Máximo: %.4f m\n', maximo_ub);
fprintf('Curtose: %.4f\n', curtose_val_ub);
fprintf('Assimetria: %.4f\n', assimetria_val_ub);

%% 8
decim_ub = max(1, round(length(tempo_ub)/5000));
t_plot_ub = tempo_ub(1:decim_ub:end);
nivel_plot_ub = NivelMar_ub(1:decim_ub:end);

coef_ub = polyfit(tempo_ub, NivelMar_ub, 1);
tendencia_ub = polyval(coef_ub, tempo_ub);
tend_plot_ub = tendencia_ub(1:decim_ub:end);
taxa_mm_ano_ub = coef_ub(1)*1000;

figure('Name', '(8) Série Temporal Ubatuba', 'Position', [100 100 900 500]);
plot(t_plot_ub, nivel_plot_ub, 'Color', [0.6 0.7 0.9], 'LineWidth', 0.5); hold on;
plot(t_plot_ub, tend_plot_ub, 'Color', [1 0.6 0.6], 'LineWidth', 2);
yline(media_ub, 'Color', [1 0.9 0.6], 'LineStyle', '--', 'LineWidth', 1.5);
yline(media_ub+dp_ub, 'Color', [0.7 0.9 0.7], 'LineStyle', '--', 'LineWidth', 1);
yline(media_ub-dp_ub, 'Color', [0.7 0.9 0.7], 'LineStyle', '--', 'LineWidth', 1);
yline(media_ub+2*dp_ub, 'Color', [0.8 0.7 0.9], 'LineStyle', '--', 'LineWidth', 0.8);
yline(media_ub-2*dp_ub, 'Color', [0.8 0.7 0.9], 'LineStyle', '--', 'LineWidth', 0.8);
yline(media_ub+3*dp_ub, 'Color', [1 0.8 0.7], 'LineStyle', '--', 'LineWidth', 0.5);
yline(media_ub-3*dp_ub, 'Color', [1 0.8 0.7], 'LineStyle', '--', 'LineWidth', 0.5);

xlabel('Ano'); ylabel('Nível do mar (m)');
title('(8) Série Temporal com Tendência e Faixas de Desvio – Ubatuba');
legend('Dados', sprintf('Tendência (%.2f mm/ano)', taxa_mm_ano_ub), 'Média', ...
       '±1σ', '', '±2σ', '', '±3σ', '', 'Location', 'best');
grid on; hold off;

fprintf('\n(8) Taxa de variação: %.2f mm/ano\n', taxa_mm_ano_ub);

%% 9
[n_ub, edges_ub] = histcounts(NivelMar_ub, 'Normalization', 'count');
max_obs_classe_ub = max(n_ub);
percentis_ub = prctile(NivelMar_ub, [10, 25, 75, 90]);

figure('Name', '(9) Histograma Ubatuba', 'Position', [150 150 800 500]);
histogram(NivelMar_ub, 25, 'FaceColor', [0.7 0.9 0.7], 'EdgeColor', [0.5 0.5 0.5]);
xlabel('Nível do mar (m)'); ylabel('Frequência');
title('(9) Histograma dos Dados – Ubatuba');
grid on; hold on;
cores_pastel = {[1 0.6 0.6], [1 0.8 0.6], [0.8 0.7 0.9], [0.6 0.7 0.9]};
nomes_perc_ub = {'10º','25º','75º','90º'};
for i = 1:4
    xline(percentis_ub(i), 'Color', cores_pastel{i}, 'LineWidth', 2, ...
        'DisplayName', sprintf('%s percentil = %.3f m', nomes_perc_ub{i}, percentis_ub(i)));
end
legend('Location', 'best');

fprintf('\n=== (9) HISTOGRAMA ===\n');
fprintf('Máximo nº de observações numa classe: %d\n', max_obs_classe_ub);
fprintf('10º percentil: %.4f m\n', percentis_ub(1));
fprintf('25º percentil: %.4f m\n', percentis_ub(2));
fprintf('75º percentil: %.4f m\n', percentis_ub(3));
fprintf('90º percentil: %.4f m\n', percentis_ub(4));

%% 10
params_ev_ub = evfit(NivelMar_ub);
mu_ev_ub = params_ev_ub(1); beta_ev_ub = params_ev_ub(2);
x_vals_ub = linspace(minimo_ub-0.1, maximo_ub+0.1, 500);
pdf_norm_ub = normpdf(x_vals_ub, media_ub, dp_ub);
pdf_gumbel_ub = evpdf(x_vals_ub, mu_ev_ub, beta_ev_ub);

figure('Name', '(10) Densidades Ubatuba', 'Position', [200 200 800 500]);
plot(x_vals_ub, pdf_norm_ub, 'Color', [0.6 0.7 0.9], 'LineWidth', 2); hold on;
plot(x_vals_ub, pdf_gumbel_ub, 'Color', [1 0.6 0.6], 'LineWidth', 2);
xlabel('Nível do mar (m)'); ylabel('Densidade de probabilidade');
title('(10) Funções Densidade de Probabilidade – Ubatuba');
legend('Normal', 'Gumbel (Valor Extremo)', 'Location', 'best');
grid on;

limiares_ub = [media_ub+dp_ub, percentis_ub(4), media_ub-dp_ub];
nomes_prob_ub = {'P(X > média+σ)', 'P(X > 90º percentil)', 'P(X < média-σ)'};
fprintf('\n=== (10) PROBABILIDADES ===\n');
for i = 1:3
    if i == 3
        p_norm_ub = normcdf(limiares_ub(i), media_ub, dp_ub);
        p_gumbel_ub = evcdf(limiares_ub(i), mu_ev_ub, beta_ev_ub);
    else
        p_norm_ub = 1 - normcdf(limiares_ub(i), media_ub, dp_ub);
        p_gumbel_ub = 1 - evcdf(limiares_ub(i), mu_ev_ub, beta_ev_ub);
    end
    fprintf('%s:\n  Normal: %.6f\n  Gumbel: %.6f\n', nomes_prob_ub{i}, p_norm_ub, p_gumbel_ub);
end

%% 11
Fs_ub = 1 / mean(diff(tempo_ub));
n_ub = length(NivelMar_ub);
Y_ub = fft(NivelMar_ub - media_ub);
P2_ub = abs(Y_ub/n_ub);
P1_ub = P2_ub(1:floor(n_ub/2)+1);
P1_ub(2:end-1) = 2*P1_ub(2:end-1);
freq_ub = Fs_ub*(0:(n_ub/2))/n_ub;
omega_ub = 2*pi*freq_ub;
periodo_ub = 1./freq_ub; periodo_ub(1) = NaN;

[~, idx_ub] = sort(P1_ub(2:end), 'descend');
idx_5_ub = idx_ub(1:5) + 1;
fprintf('\n=== (11) ANÁLISE DE FOURIER (5 maiores amplitudes) ===\n');
fprintf('Amplitude (m)   ω (rad/ano)   Período (anos)   Interpretação\n');
for i = 1:5
    amp_ub = P1_ub(idx_5_ub(i));
    w_ub = omega_ub(idx_5_ub(i));
    T_ub = periodo_ub(idx_5_ub(i));
    if T_ub > 0.8 && T_ub < 1.2
        interp_ub = 'Anual (sazonal)';
    elseif T_ub > 0.4 && T_ub < 0.6
        interp_ub = 'Semestral';
    elseif T_ub > 1.5
        interp_ub = 'Interanual';
    else
        interp_ub = 'Outras';
    end
    fprintf('%-12.6f   %-10.4f   %-12.2f   %s\n', amp_ub, w_ub, T_ub, interp_ub);
end

figure('Name', '(11) Espectro de Fourier Ubatuba', 'Position', [250 250 800 400]);
stem(freq_ub(2:100), P1_ub(2:100), 'Color', [0.8 0.7 0.9], 'Marker', 'none', 'LineWidth', 1);
xlabel('Frequência (ciclos/ano)'); ylabel('Amplitude (m)');
title('(11) Espectro de Amplitudes (primeiras 100 frequências) – Ubatuba');
grid on;

%% 12
media_mensal_ub = zeros(12,1);
std_mensal_ub = zeros(12,1);
for i = 1:12
    dados_mes_ub = NivelMar_ub(Mes_ub == i);
    if isempty(dados_mes_ub)
        media_mensal_ub(i) = NaN; std_mensal_ub(i) = NaN;
    else
        media_mensal_ub(i) = mean(dados_mes_ub);
        std_mensal_ub(i) = std(dados_mes_ub);
    end
end

tabela_mensal_ub = table((1:12)', media_mensal_ub, std_mensal_ub, ...
    'VariableNames', {'Mes','Media_m','DesvioPadrao_m'});
disp('=== (12) MÉDIAS MENSAIS E DESVIOS – UBATUBA ===');
disp(tabela_mensal_ub);

[maior_media_ub, idx_maior_ub] = max(media_mensal_ub);
[menor_media_ub, idx_menor_ub] = min(media_mensal_ub);
[maior_std_ub, idx_std_ub] = max(std_mensal_ub);
fprintf('Mês com maior média mensal: %d (%.4f m)\n', idx_maior_ub, maior_media_ub);
fprintf('Mês com menor média mensal: %d (%.4f m)\n', idx_menor_ub, menor_media_ub);
fprintf('Mês com maior variabilidade: %d (%.4f m)\n', idx_std_ub, maior_std_ub);

figure('Name', '(12) Médias Mensais Ubatuba', 'Position', [300 300 800 450]);
bar(media_mensal_ub, 'FaceColor', [0.7 0.8 1]);
hold on;
errorbar(1:12, media_mensal_ub, std_mensal_ub, 'Color', [1 0.6 0.6], 'LineStyle', 'none', ...
    'LineWidth', 1.5, 'CapSize', 10);
xlabel('Mês'); ylabel('Nível do mar (m)');
title('(12) Médias Mensais com Desvio Padrão – Ubatuba');
xticks(1:12); grid on;

%% 13
inicio = datetime(2020,1,1,0,0,0);
fim = datetime(2020,12,31,23,0,0);
tempo_grid = (inicio:hours(1):fim)';

data_c = datetime(Cananeia2020.Ano, Cananeia2020.Mes, Cananeia2020.Dia, ...
                  Cananeia2020.Hora, 0, 0);
nivel_c = Cananeia2020.NivelMar;
valid_c = ~isnan(nivel_c);
nivel_can = interp1(data_c(valid_c), nivel_c(valid_c), tempo_grid, 'linear', NaN);

data_u = datetime(Ubatuba2020.Ano, Ubatuba2020.Mes, Ubatuba2020.Dia, ...
                  Ubatuba2020.Hora, 0, 0);
nivel_u = Ubatuba2020.NivelMar;
valid_u = ~isnan(nivel_u);
nivel_ub = interp1(data_u(valid_u), nivel_u(valid_u), tempo_grid, 'linear', NaN);

ok = ~isnan(nivel_can) & ~isnan(nivel_ub);
nivel_can = nivel_can(ok);
nivel_ub = nivel_ub(ok);
tempo_ok = tempo_grid(ok);

ano = year(tempo_ok) + (day(tempo_ok,'dayofyear')-1)/365.25 + hour(tempo_ok)/(365.25*24);

dif = nivel_can - nivel_ub;

fprintf('\n=== (13) ESTATÍSTICAS DA DIFERENÇA ===\n');
fprintf('Média: %.4f m\n', mean(dif));
fprintf('Desvio: %.4f m\n', std(dif));
fprintf('Mediana: %.4f m\n', median(dif));
fprintf('Moda: %.4f m\n', mode(dif));
fprintf('Mínimo: %.4f m\n', min(dif));
fprintf('Máximo: %.4f m\n', max(dif));
fprintf('Curtose: %.4f\n', kurtosis(dif));
fprintf('Assimetria: %.4f\n', skewness(dif));

figure(13); clf;
plot(ano, dif, 'b-', 'LineWidth', 0.8); hold on;
yline(0, 'k--', 'LineWidth', 1);
xlabel('Ano'); ylabel('Diferença (m)');
title('(13) Diferença Cananéia - Ubatuba');
grid on; hold off;

%% 14
r = corrcoef(nivel_can, nivel_ub);
r = r(1,2);
R2 = r^2;
MAE = mean(abs(dif));
MAE_rel = MAE / mean(nivel_can) * 100;
num = sum((nivel_can - nivel_ub).^2);
den = sum((abs(nivel_can - mean(nivel_can)) + abs(nivel_ub - mean(nivel_can))).^2);
d = 1 - num/den;

fprintf('\n=== (14) MÉTRICAS ===\n');
fprintf('r: %.4f\n', r);
fprintf('R²: %.4f\n', R2);
fprintf('MAE: %.4f m\n', MAE);
fprintf('Erro relativo: %.2f %%\n', MAE_rel);
fprintf('Índice de concordância: %.4f\n', d);

figure(14); clf;
scatter(nivel_can, nivel_ub, 10, 'b', 'filled'); hold on;
limites = [min([nivel_can; nivel_ub]), max([nivel_can; nivel_ub])];
plot(limites, limites, 'k--', 'LineWidth', 1.5);
p = polyfit(nivel_can, nivel_ub, 1);
plot(limites, polyval(p, limites), 'r-', 'LineWidth', 2);
xlabel('Cananéia (m)'); ylabel('Ubatuba (m)');
title('(14) Espalhamento Cananéia vs Ubatuba');
legend('Dados', '1:1', sprintf('Regressão (r=%.3f)', r), 'Location', 'best');
axis equal; grid on; hold off;

%% 15
max_lag = 720;
[cross, lags] = xcorr(nivel_can - mean(nivel_can), nivel_ub - mean(nivel_ub), max_lag, 'normalized');
[corr_max, idx] = max(abs(cross));
lag_max = lags(idx);
corr_max_val = cross(idx);

fprintf('\n=== (15) CORRELAÇÃO CRUZADA ===\n');
fprintf('Máxima correlação: %.4f\n', corr_max_val);
fprintf('Defasagem: %d horas (%.2f dias)\n', lag_max, lag_max/24);

figure(15); clf;
plot(lags/24, cross, 'b-', 'LineWidth', 1); hold on;
plot(lag_max/24, corr_max_val, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Defasagem (dias)'); ylabel('Correlação');
title('(15) Correlação cruzada');
grid on;
legend('Correlação', sprintf('Pico: r=%.3f em %.1f dias', corr_max_val, lag_max/24));