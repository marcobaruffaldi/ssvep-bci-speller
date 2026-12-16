%% =========================================================
%  OpenBMI SSVEP - EMD (IMF adaptativa) + Goertzel
%  + FATIGA ROBUSTA (cambios mínimos pero bien defendibles):
%   - f_nat (pico alfa) SOLO si el pico es "real" (SNR/prominencia suficiente)
%   - Umbral SNR auto-calibrado con PRE (percentil 25)
%   - Fatigue Index compuesto: FI_total = 0.5*FI_f + 0.5*FI_p
%     FI_f: caída relativa de f_nat
%     FI_p: caída relativa de la prominencia alfa (SNR del pico)
%   - Reporte % ventanas válidas (calidad)
%
%  Datos:
%   TE.pre_rest  : [60000 x 62]
%   TE.post_rest : [60000 x 62]
%% =========================================================
clc; clear; close all;

%% LOAD
matfile = fullfile(fileparts(mfilename('fullpath')), 'data', 'sess02_subj16_EEG_SSVEP.mat');
if ~isfile(matfile)
    error('ssvepSpeller:MissingInput', ...
        'Input file not found: %s. See data/README.md for the required local inputs.', matfile);
end

S  = load(matfile);
TE = S.EEG_SSVEP_test;

fs   = TE.fs;
chan = string(TE.chan);

stimFreqs = [12, 8.57, 6.67, 5.45];

%% PARAMETROS (speller)
bp   = [3 60];
ord  = 4;
Nh   = 3;             % armónicos para speller
maxNumIMF = 6;

occIdx = find(ismember(lower(chan), lower(["O1","Oz","O2"])));

[bBP,aBP] = butter(ord, bp/(fs/2), 'bandpass');

ytrue = get_true_labels(TE);

%% Config dinámica speller
Tdec_sec  = 4.0;
win_sec   = 1.0;
step_sec  = 0.5;

fprintf("Running EMD-energy with temporal weighting + stability/confidence on TEST...\n");

[yhat, debug] = classify_emd_energy_weighted_adaptiveIMF( ...
    TE.smt, fs, occIdx, bBP, aBP, stimFreqs, Nh, maxNumIMF, ...
    win_sec, step_sec, Tdec_sec);

acc = mean(yhat == ytrue);
fprintf("Accuracy TEST = %.2f%%\n", 100*acc);

%% =========================================================
%  FATIGA: f_nat (PRE vs POST) con control de calidad del pico alfa
%% =========================================================
if isfield(TE,'pre_rest') && isfield(TE,'post_rest') && ~isempty(TE.pre_rest) && ~isempty(TE.post_rest)

    fprintf("\nEstimating fatigue via f_nat + alpha peak quality (PRE vs POST)...\n");

    pre_rest  = double(TE.pre_rest);   % [60000 x 62]
    post_rest = double(TE.post_rest);  % [60000 x 62]

    % Config f_nat
    alphaBand     = [7 13];    % banda alfa más estándar (menos sesgo que 6-14)
    winNat_sec    = 4.0;       % 4 s -> resolución ~0.25 Hz
    stepNat_sec   = 2.0;       % 50% solape
    maxNumIMF_nat = maxNumIMF;

    % --- Paso 1: pre-estimación en PRE con umbral suave (para obtener distribución SNR) ---
    thr_init = 1.2; % suave para no tirar demasiado al inicio
    [~, dbgPre_init] = estimate_fnat_emd(pre_rest, fs, occIdx, bBP, aBP, ...
        winNat_sec, stepNat_sec, maxNumIMF_nat, alphaBand, thr_init);

    snr_pre_vals = dbgPre_init.alphaSNR_all;
    snr_pre_vals = snr_pre_vals(isfinite(snr_pre_vals));

    if isempty(snr_pre_vals)
        warning("No se pudo estimar SNR alfa en PRE (todo NaN). Usando thr fijo=1.5.");
        thr_auto = 1.5;
    else
        thr_auto = prctile(snr_pre_vals, 25); % descarta el 25% peor (auto por sujeto)
        thr_auto = max(thr_auto, 1.2);        % evita umbral ridículamente bajo
    end

    fprintf("Auto-threshold alpha SNR (PRE, 25th pct) = %.2f\n", thr_auto);

    % --- Paso 2: estimación FINAL con umbral auto (mismo criterio PRE y POST) ---
    [f_pre,  dbgPre]  = estimate_fnat_emd(pre_rest,  fs, occIdx, bBP, aBP, ...
        winNat_sec, stepNat_sec, maxNumIMF_nat, alphaBand, thr_auto);
    [f_post, dbgPost] = estimate_fnat_emd(post_rest, fs, occIdx, bBP, aBP, ...
        winNat_sec, stepNat_sec, maxNumIMF_nat, alphaBand, thr_auto);

    % Calidad (% válidas)
    valid_pre_pct  = 100*mean(isfinite(dbgPre.fnat_all));
    valid_post_pct = 100*mean(isfinite(dbgPost.fnat_all));

    fprintf("Valid windows/ch (PRE)  = %.1f%%\n", valid_pre_pct);
    fprintf("Valid windows/ch (POST) = %.1f%%\n", valid_post_pct);

    % Métricas robustas
    snr_pre  = median(dbgPre.alphaSNR_all,  'omitnan');   % prominencia alfa (robusta)
    snr_post = median(dbgPost.alphaSNR_all, 'omitnan');

    % Índices
    dF   = f_post - f_pre;
    FI_f = (f_pre - f_post) / (f_pre + eps);         % caída relativa de f_nat
    FI_p = (snr_pre - snr_post) / (snr_pre + eps);   % caída relativa de SNR alfa (prominencia)
    FI_total = 0.5*FI_f + 0.5*FI_p;

    fprintf("f_nat PRE  = %.2f Hz\n", f_pre);
    fprintf("f_nat POST = %.2f Hz\n", f_post);
    fprintf("Δf_nat (post-pre) = %.2f Hz\n", dF);
    fprintf("alphaSNR PRE  = %.2f\n", snr_pre);
    fprintf("alphaSNR POST = %.2f\n", snr_post);
    fprintf("FI_f = %.4f   FI_p = %.4f   FI_total = %.4f\n", FI_f, FI_p, FI_total);

    % --- Figuras fatiga ---
    figure('Color','w');
    subplot(1,2,1);
    histogram(dbgPre.fnat_all, 'BinWidth', 0.1); grid on;
    xlabel('f_{nat} [Hz]'); ylabel('Recuentos');
    title(sprintf('PRE: f_{nat} (mediana=%.2f Hz)', f_pre));

    subplot(1,2,2);
    histogram(dbgPost.fnat_all, 'BinWidth', 0.1); grid on;
    xlabel('f_{nat} [Hz]'); ylabel('Recuentos');
    title(sprintf('POST: f_{nat} (mediana=%.2f Hz)', f_post));

    figure('Color','w');
    subplot(1,2,1);
    histogram(dbgPre.alphaSNR_all, 'BinWidth', 0.2); grid on;
    xlabel('alpha SNR (pico/mediana banda)'); ylabel('Recuentos');
    title(sprintf('PRE: alpha SNR (mediana=%.2f, thr=%.2f)', snr_pre, thr_auto));

    subplot(1,2,2);
    histogram(dbgPost.alphaSNR_all, 'BinWidth', 0.2); grid on;
    xlabel('alpha SNR (pico/mediana banda)'); ylabel('Recuentos');
    title(sprintf('POST: alpha SNR (mediana=%.2f, thr=%.2f)', snr_post, thr_auto));

    figure('Color','w'); hold on; grid on;
    plot(dbgPre.tCenters,  dbgPre.fnat_by_window,  '-o', 'LineWidth', 1.2);
    plot(dbgPost.tCenters, dbgPost.fnat_by_window, '-o', 'LineWidth', 1.2);
    xlabel('Tiempo [s]'); ylabel('f_{nat} por ventana [Hz]');
    legend('PRE','POST','Location','best');
    title('Evolución temporal de f_{nat} (mediana sobre canales; solo ventanas válidas)');

    figure('Color','w'); hold on; grid on;
    plot(dbgPre.tCenters,  dbgPre.alphaSNR_by_window,  '-o', 'LineWidth', 1.2);
    plot(dbgPost.tCenters, dbgPost.alphaSNR_by_window, '-o', 'LineWidth', 1.2);
    xlabel('Tiempo [s]'); ylabel('alpha SNR por ventana');
    legend('PRE','POST','Location','best');
    title('Evolución de prominencia alfa (alpha SNR)');

else
    warning("No se han encontrado TE.pre_rest y/o TE.post_rest. Revisa el .mat.");
end

%% =========================================================
% FIGURAS SPeller
%% =========================================================
figure('Color','w');
confusionchart(ytrue, yhat);
title('Confusion Matrix (TEST) - EMD adaptive IMF + weighted windows');

isCorrect = (yhat == ytrue);

figure('Color','w');
histogram(debug.stability, 'BinWidth', 0.05);
grid on; xlabel('Estabilidad (fracción de ventanas consistentes)');
ylabel('Número de ensayos');
title('Estabilidad temporal de la decisión (TEST)');

figure('Color','w');
histogram(debug.conf_margin, 'BinWidth', 0.05);
grid on; xlabel('Confianza (margen normalizado)');
ylabel('Número de ensayos');
title('Confianza de la decisión (margen S1-S2) (TEST)');

figure('Color','w'); hold on; grid on;
scatter(debug.stability(isCorrect),   debug.conf_margin(isCorrect),  40, 'o', 'LineWidth', 1.2);
scatter(debug.stability(~isCorrect),  debug.conf_margin(~isCorrect), 40, 'x', 'LineWidth', 1.2);
xlabel('Estabilidad'); ylabel('Confianza (margen normalizado)');
legend({'Correcto','Error'}, 'Location','best');
title('Relación estabilidad–confianza vs acierto (TEST)');

figure('Color','w');
subplot(1,2,1);
stab = debug.stability(:);
if all(isCorrect) || all(~isCorrect)
    boxplot(stab); grid on;
    title('Estabilidad (solo 1 grupo)');
else
    grp = categorical(isCorrect(:), [0 1], {'Error','Correcto'});
    boxplot(stab, grp, 'Labels', {'Error','Correcto'}); grid on;
    title('Estabilidad por acierto');
end
ylabel('Estabilidad');

subplot(1,2,2);
confm = debug.conf_margin(:);
if all(isCorrect) || all(~isCorrect)
    boxplot(confm); grid on;
    title('Confianza (solo 1 grupo)');
else
    grp = categorical(isCorrect(:), [0 1], {'Error','Correcto'});
    boxplot(confm, grp, 'Labels', {'Error','Correcto'}); grid on;
    title('Confianza por acierto');
end
ylabel('Confianza (margen)');

trShow = 1;
scoresWin = squeeze(debug.scores_per_win(trShow,:,:)); % [W x K]
weights = debug.weights(:);

figure('Color','w');
subplot(2,1,1);
plot(scoresWin, 'LineWidth', 1.2); grid on;
xlabel('Ventana'); ylabel('Score normalizado');
legend(string(stimFreqs)+"Hz",'Location','eastoutside');
title(sprintf('Scores por ventana (normalizados) - Ensayo %d', trShow));

subplot(2,1,2);
bar(weights); grid on;
xlabel('Ventana'); ylabel('Peso');
title('Pesos temporales aplicados (central > extremos)');

figure('Color','w');
histogram(debug.imf_selected(:), 'BinMethod','integers');
grid on; xlabel('IMF seleccionada (índice)');
ylabel('Recuentos');
title('Distribución de IMF seleccionadas (speller)');

%% =========================================================
% FUNCTIONS
%% =========================================================

function [yhat, debug] = classify_emd_energy_weighted_adaptiveIMF( ...
    smt, fs, chIdx, bBP, aBP, stimFreqs, Nh, maxNumIMF, win_sec, step_sec, Tdec_sec)

[Ns, Ntr, ~] = size(smt);
K = numel(stimFreqs);

winS  = round(win_sec  * fs);
stepS = round(step_sec * fs);
TdecS = round(Tdec_sec * fs);
TdecS = min(TdecS, Ns);

starts = 1:stepS:(TdecS - winS + 1);
W = numel(starts);

weights = make_temporal_weights(W);
weights = weights / sum(weights);

yhat = zeros(Ntr,1);

debug.scores_per_win = zeros(Ntr, W, K);
debug.weights = weights(:);
debug.stability = zeros(Ntr,1);
debug.conf_margin = zeros(Ntr,1);
debug.conf_ratio  = zeros(Ntr,1);
debug.winner_per_win = zeros(Ntr, W);
debug.score_final = zeros(Ntr, K);
debug.imf_selected = zeros(Ntr, W, numel(chIdx));

bins = zeros(K, Nh);
for c = 1:K
    for h = 1:Nh
        f = h * stimFreqs(c);
        kbin = round(f * winS / fs) + 1;
        kbin = max(1, min(winS, kbin));
        bins(c,h) = kbin;
    end
end

for tr = 1:Ntr
    Xtrial = double(squeeze(smt(:, tr, chIdx))); % [Ns x Nocc]
    Nocc = size(Xtrial,2);

    score_sum = zeros(1,K);

    for w = 1:W
        idx = starts(w):(starts(w)+winS-1);
        X = Xtrial(idx, :);

        X = X - mean(X,2);
        X = filtfilt(bBP, aBP, X);
        X = X - mean(X,1);

        score_w = zeros(1,K);

        for cc = 1:Nocc
            xraw = X(:,cc);

            imf = emd(xraw, 'MaxNumIMF', maxNumIMF);
            Nimf = size(imf,2);

            % Selección IMF sin sesgo: maximiza energía total en todas clases+armónicos
            bestIMF = 1;
            bestE   = -inf;

            for m = 1:Nimf
                xm = imf(:,m);
                Etot = 0;
                for c = 1:K
                    for h = 1:Nh
                        g = goertzel(xm, bins(c,h));
                        Etot = Etot + abs(g).^2;
                    end
                end
                if Etot > bestE
                    bestE = Etot;
                    bestIMF = m;
                end
            end

            debug.imf_selected(tr,w,cc) = bestIMF;
            xsel = imf(:,bestIMF);

            for c = 1:K
                sc = 0;
                for h = 1:Nh
                    g = goertzel(xsel, bins(c,h));
                    sc = sc + abs(g).^2;
                end
                score_w(c) = score_w(c) + sc;
            end
        end

        score_w = score_w / (sum(score_w) + eps);

        debug.scores_per_win(tr,w,:) = score_w;
        [~, winClass] = max(score_w);
        debug.winner_per_win(tr,w) = winClass;

        score_sum = score_sum + weights(w) * score_w;
    end

    debug.score_final(tr,:) = score_sum;
    [~, yhat(tr)] = max(score_sum);

    debug.stability(tr) = mean(debug.winner_per_win(tr,:) == yhat(tr));

    s = score_sum(:);
    sSorted = sort(s, 'descend');
    S1 = sSorted(1);
    S2 = sSorted(2);

    debug.conf_margin(tr) = (S1 - S2) / (S1 + eps);
    debug.conf_ratio(tr)  = S1 / (sum(s) + eps);
end

end

function [f_nat, dbg] = estimate_fnat_emd(X60, fs, chIdx, bBP, aBP, win_sec, step_sec, maxNumIMF, alphaBand, snrThr)
% Estima f_nat en reposo con EMD + control de calidad:
% - Por ventana y canal: elige IMF con MAYOR alphaSNR dentro de alphaBand
% - Solo acepta el pico si alphaSNR >= snrThr; si no, NaN
% - f_nat ventana = mediana sobre canales (solo válidas)
% - f_nat global  = mediana de todas las válidas
% - alphaSNR se define como: ppk / median(P_band)

Ns = size(X60,1);
winS  = round(win_sec*fs);
stepS = round(step_sec*fs);

starts = 1:stepS:(Ns - winS + 1);
W = numel(starts);
Nch = numel(chIdx);

fnat_all = nan(W*Nch,1);
alphaSNR_all = nan(W*Nch,1);

fnat_by_window = nan(W,1);
alphaSNR_by_window = nan(W,1);

tCenters = ((0:W-1)*stepS + winS/2)/fs;

ptr = 1;

for w = 1:W
    idx = starts(w):(starts(w)+winS-1);

    Xw = double(X60(idx, chIdx)); % [winS x Nch]
    Xw = Xw - mean(Xw,2);
    Xw = filtfilt(bBP, aBP, Xw);
    Xw = Xw - mean(Xw,1);

    fnat_ch = nan(Nch,1);
    snr_ch  = nan(Nch,1);

    for cc = 1:Nch
        xraw = Xw(:,cc);

        imf = emd(xraw, 'MaxNumIMF', maxNumIMF);
        Nimf = size(imf,2);

        bestSNR = -inf;
        bestF   = nan;
        bestValid = false;

        for m = 1:Nimf
            xm = imf(:,m);
            [fpk, ~, snrPk, isValid] = alpha_peak_fft(xm, fs, alphaBand, snrThr);

            % Preferimos IMFs con pico válido; dentro de ellas, maximizamos SNR
            if isValid && snrPk > bestSNR
                bestSNR = snrPk;
                bestF = fpk;
                bestValid = true;
            end
        end

        if bestValid
            fnat_ch(cc) = bestF;
            snr_ch(cc)  = bestSNR;
        else
            fnat_ch(cc) = nan;
            snr_ch(cc)  = nan;
        end

        fnat_all(ptr) = fnat_ch(cc);
        alphaSNR_all(ptr) = snr_ch(cc);
        ptr = ptr + 1;
    end

    fnat_by_window(w) = median(fnat_ch, 'omitnan');
    alphaSNR_by_window(w) = median(snr_ch, 'omitnan');
end

f_nat = median(fnat_all, 'omitnan');

dbg.fnat_all = fnat_all;
dbg.alphaSNR_all = alphaSNR_all;
dbg.fnat_by_window = fnat_by_window;
dbg.alphaSNR_by_window = alphaSNR_by_window;
dbg.tCenters = tCenters;

end

function [fpk, ppk, snrPk, isValid] = alpha_peak_fft(x, fs, alphaBand, snrThr)
% Pico máximo en alphaBand + calidad (alpha SNR)
% snrPk = ppk / median(P_band)  (robusto)
% isValid = snrPk >= snrThr

x = x - mean(x);
N = numel(x);
xw = x .* hann(N);

X = fft(xw);
P2 = (abs(X)/N).^2;
P1 = P2(1:floor(N/2)+1);
f  = (0:floor(N/2))*fs/N;

mask = (f >= alphaBand(1) & f <= alphaBand(2));
ff = f(mask);
Pf = P1(mask);

if isempty(Pf) || all(~isfinite(Pf))
    fpk = nan; ppk = nan; snrPk = nan; isValid = false;
    return;
end

[ppk, idx] = max(Pf);
fpk = ff(idx);

floorBand = median(Pf);  % robusto
snrPk = ppk / (floorBand + eps);

isValid = isfinite(snrPk) && (snrPk >= snrThr);
end

function weights = make_temporal_weights(W)
if W == 7
    weights = [0.5 0.8 1.0 1.0 1.0 0.8 0.5];
    return;
end
x = linspace(0,1,W);
alpha = 0.5;
weights = ones(1,W);
for i = 1:W
    if x(i) < alpha/2
        weights(i) = 0.5*(1 + cos(2*pi*(x(i)/alpha - 1)));
    elseif x(i) > 1 - alpha/2
        weights(i) = 0.5*(1 + cos(2*pi*(x(i)/alpha - 2/alpha + 1)));
    else
        weights(i) = 1;
    end
end
weights = 0.5 + 0.5*weights;
end

function ytrue = get_true_labels(S)
if isfield(S,'y_dec') && ~isempty(S.y_dec)
    ytrue = double(S.y_dec(:));
else
    YL = S.y_logic;
    [~, ytrue] = max(double(YL), [], 1);
    ytrue = ytrue(:);
end

end



%%
% ===== ITR standard (Wolpaw) =====
function [bpt, bpm] = itr_wolpaw(P, N, Tsec)
    epsP = 1e-12;                 % evita log(0)
    P = min(max(P, epsP), 1-epsP);

    bpt = log2(N) + P*log2(P) + (1-P)*log2((1-P)/(N-1));
    bpm = bpt * 60 / Tsec;
end

P = acc;          % mean(yhat==ytrue)
N = 4;

T = Tdec_sec;     % 4.0 se conti solo stimolazione

[bpt4, bpm4] = itr_wolpaw(P, N, T);
fprintf("ITR (4-class): %.3f bits/trial | %.2f bits/min\n", bpt4, bpm4);
