%% DTMF ENCODER AND DECODER  (simple version)
% Course links: Signals & Systems (sampling, aliasing, Fourier analysis)
%               Digital Signal Processing (DFT/FFT, Goertzel algorithm)
% Run this whole file with the Run button, or type dtmf_simple in the Command Window.
clear; clc; close all;
rng(1);                                   % same random numbers every run

%% 1. Settings and the DTMF table
fs = 8000;                                % sampling frequency (Hz)
T  = 0.1;                                 % duration of each key tone (s)
N  = round(T*fs);                         % samples per key = 800
t  = (0:N-1)/fs;                          % time axis for ONE tone

keys  = ['1' '2' '3' 'A';                 % row    -> low  frequency
         '4' '5' '6' 'B';                 % column -> high frequency
         '7' '8' '9' 'C';
         '*' '0' '#' 'D'];
lowF  = [697 770 852 941];
highF = [1209 1336 1477 1633];

%% 2. ENCODER: each key = sine at low freq + sine at high freq
message = '4085';
x = [];
for k = 1:length(message)
    [r, c] = find(keys == message(k));    % row and column of this key
    tone = sin(2*pi*lowF(r)*t) + sin(2*pi*highF(c)*t);
    x = [x tone];                         % put the tones one after another
end

figure(1);
subplot(2,1,1); plot((0:length(x)-1)/fs, x);
xlabel('Time (s)'); ylabel('Amplitude'); title(['DTMF signal for ' message]);
X1 = abs(fft(x(1:N)));                    % spectrum of the first key only
f  = (0:N-1)*fs/N;
subplot(2,1,2); plot(f(1:N/2), X1(1:N/2)); xlim([0 2000]);
xlabel('Frequency (Hz)'); ylabel('|X(f)|'); title('Spectrum of first key: two peaks');

%% 3. DECODER using the FFT
decoded_fft = decode(x, N, fs, keys, lowF, highF, 'fft');
fprintf('Sent    : %s\n', message);
fprintf('FFT     : %s\n', decoded_fft);

%% 4. DECODER using the Goertzel algorithm (computes only the 8 needed frequencies)
decoded_g = decode(x, N, fs, keys, lowF, highF, 'goertzel');
fprintf('Goertzel: %s\n', decoded_g);

%% 5. Effect of noise: accuracy versus SNR
snrList = -30:3:0;                        % dB (negative SNR: noise is stronger than the signal)
nTrials = 200;
acc = zeros(1, length(snrList));
symbols = '0123456789*#ABCD';
for s = 1:length(snrList)
    correct = 0;
    for tr = 1:nTrials
        m = symbols(randi(16, 1, 4));                 % random 4-key message
        xm = [];
        for k = 1:4
            [r, c] = find(keys == m(k));
            xm = [xm sin(2*pi*lowF(r)*t) + sin(2*pi*highF(c)*t)]; %#ok<AGROW>
        end
        sigma = sqrt(mean(xm.^2) / 10^(snrList(s)/10));   % noise level for this SNR
        y = xm + sigma*randn(size(xm));
        correct = correct + sum(decode(y, N, fs, keys, lowF, highF, 'fft') == m);
    end
    acc(s) = 100*correct/(4*nTrials);
end
figure(2);
plot(snrList, acc, '-o', 'LineWidth', 1.5); grid on;
xlabel('SNR (dB)'); ylabel('Keys decoded correctly (%)');
title('DTMF decoder accuracy vs noise');

%% 6. Aliasing: what happens if fs is too low? (770 Hz + 1633 Hz)
fsLow = 2000;                             % Nyquist = 1000 Hz, but 1633 Hz > 1000 Hz
tl = (0:399)/fsLow;
xl = sin(2*pi*770*tl) + sin(2*pi*1633*tl);
Xl = abs(fft(xl, 4096));  fl = (0:4095)*fsLow/4096;
figure(3);
plot(fl(1:2048), Xl(1:2048)); xlabel('Frequency (Hz)'); grid on;
title('fs = 2000 Hz: the 1633 Hz tone appears at 367 Hz (aliasing)');

%% ---------- local functions (must stay at the END of the file) ----------
function out = decode(y, N, fs, keys, lowF, highF, method)
    nKeys = floor(length(y)/N);           % we know every key lasts N samples
    out = '';
    for k = 1:nKeys
        seg = y((k-1)*N+1 : k*N);         % cut out one key
        if strcmp(method, 'fft')
            X = abs(fft(seg));
            pL = zeros(1,4);  pH = zeros(1,4);
            for i = 1:4
                bL = round(lowF(i)*N/fs) + 1;       % FFT bin closest to the frequency
                bH = round(highF(i)*N/fs) + 1;
                pL(i) = max(X(bL-1:bL+1));          % look at the bin and its neighbours
                pH(i) = max(X(bH-1:bH+1));
            end
        else                                         % Goertzel algorithm
            pL = zeros(1,4);  pH = zeros(1,4);
            for i = 1:4
                pL(i) = goertzel_power(seg, lowF(i), fs);
                pH(i) = goertzel_power(seg, highF(i), fs);
            end
        end
        [~, r] = max(pL);                 % strongest low tone  -> row
        [~, c] = max(pH);                 % strongest high tone -> column
        out(end+1) = keys(r, c);          %#ok<AGROW>
    end
end

function P = goertzel_power(x, f, fs)
    w = 2*pi*f/fs;
    coeff = 2*cos(w);
    s1 = 0;  s2 = 0;
    for n = 1:length(x)
        s0 = x(n) + coeff*s1 - s2;
        s2 = s1;
        s1 = s0;
    end
    P = s1^2 + s2^2 - coeff*s1*s2;        % power at frequency f
end
