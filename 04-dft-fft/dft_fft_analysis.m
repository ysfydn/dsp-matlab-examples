%% DFT / FFT analysis
% - 8-point DFT of a signal whose tones lie exactly on the DFT grid
% - spectral leakage when a tone falls between bins
% - zero padding (denser sampling of the DTFT, no extra resolution)
% - resolving two close tones: record length, rectangular vs. Hann window
% - radix-2 FFT and circular vs. linear convolution check
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end
N = 8; n = 0:N-1; k = 0:N-1;

%% 8-point DFT of x[n] = 2 + 3cos(0.25 pi n) + 2sin(0.75 pi n)
x = 2 + 3*cos(0.25*pi*n) + 2*sin(0.75*pi*n);
% analytic: X[0]=16, X[1]=X[7]=12, X[3]=-8j, X[5]=+8j, others 0
Xa = zeros(1,N); Xa(1) = 16; Xa(2) = 12; Xa(8) = 12; Xa(4) = -8j; Xa(6) = 8j;
Xf = fft(x);
Xf = round(real(Xf)*1e10)/1e10 + 1j*round(imag(Xf)*1e10)/1e10;   % clean round-off
disp(table(k.', round(real(Xf),4).', round(imag(Xf),4).', abs(Xf).', angle(Xf).', ...
     'VariableNames', {'k','Re_X','Im_X','absX','angleX_rad'}));
fprintf('max|fft - analytic| = %g\n', max(abs(Xf-Xa)));
figure;
subplot(2,1,1); stem(k,abs(Xf),'filled'); grid on; xlabel('k'); ylabel('|X[k]|'); title('|X[k]|, 8-point DFT');
subplot(2,1,2); stem(k,angle(Xf),'filled'); grid on; xlabel('k'); ylabel('\angle X[k] [rad]'); title('\angle X[k]');
exportgraphics(gcf,fullfile('figures','dft_8point.png'),'Resolution',200);

%% X[k] = DTFT sampled at w_k = 2 pi k / N
wd = linspace(0,2*pi,2048);
Xd = x * exp(-1j*n.'*wd);                 % DTFT of the 8-sample record
figure; plot(wd/pi,abs(Xd),'LineWidth',1.2); hold on;
stem(2*k/N,abs(Xf),'r','filled'); grid on;
xlabel('\omega/\pi'); ylabel('magnitude'); legend('|X(e^{j\omega})| (DTFT)','|X[k]| at \omega = 2\pik/8');
title('DFT = samples of the DTFT at \omega_k = 2\pik/N');
exportgraphics(gcf,fullfile('figures','dft_vs_dtft.png'),'Resolution',200);

%% x2[n] with 3cos(0.3 pi n)
x2 = 2 + 3*cos(0.3*pi*n) + 2*sin(0.75*pi*n);
X2 = fft(x2);
disp(table(k.', abs(Xf).', abs(X2).', angle(X2).', 'VariableNames', {'k','absX_a','absX2','angleX2_rad'}));
figure;
subplot(2,1,1); stem(k,abs(Xf),'filled'); grid on; xlabel('k'); ylabel('|X[k]|');  title('|X[k]| (0.25\pi, on the DFT grid)');
subplot(2,1,2); stem(k,abs(X2),'filled'); grid on; xlabel('k'); ylabel('|X_2[k]|'); title('|X_2[k]| (0.3\pi, between bins -> leakage)');
exportgraphics(gcf,fullfile('figures','spectral_leakage.png'),'Resolution',200);

%% zero padding: N = 8, 16, 32 + DTFT of the 8-sample record
Xd2 = x2 * exp(-1j*n.'*wd);
mk = {'ro','gs','b^'}; ms = [12 8 5]; NN = [8 16 32];
figure; plot(wd/pi,abs(Xd2),'k','LineWidth',1.2); hold on;
for i = 1:3
    Nf = NN(i); Xz = fft(x2,Nf);
    plot(2*(0:Nf-1)/Nf, abs(Xz), mk{i}, 'MarkerSize', ms(i), 'LineWidth', 1.5);
    fprintf('N = %2d : bin spacing 2pi/N = %.4f pi rad\n', Nf, 2/Nf);
end
grid on; xlabel('\omega/\pi'); ylabel('|X_2|'); xlim([0 2]); ylim([0 22]);
legend('DTFT of 8-sample record','N = 8','N = 16','N = 32','Location','northoutside','Orientation','horizontal');
title('|FFT| of x_2[n] with zero padding (N = 8, 16, 32)');
exportgraphics(gcf,fullfile('figures','zero_padding.png'),'Resolution',200);

%% resolving cos(0.25 pi n) + cos(0.30 pi n)
Nfft = 1024; f = 2*(0:Nfft-1)/Nfft;  LL = [16 32 64];
fprintf('Theory: dw = 0.05pi. Rectangular window: L >= 2pi/dw = %d (Rayleigh), main lobe 4pi/L -> L >= %d to fully separate.\n', 2/0.05, 4/0.05);
fprintf('Hann window: main lobe 8pi/L -> needs L >= %d.\n', 8/0.05);
figure;
for i = 1:3
    L = LL(i); m = 0:L-1;
    s = cos(0.25*pi*m) + cos(0.30*pi*m);
    S = abs(fft(s,Nfft));
    subplot(4,1,i); plot(f,S,'LineWidth',1.1); grid on; xlim([0 0.6]);
    xline(0.25,'r--'); xline(0.30,'r--');
    xlabel('\omega/\pi'); ylabel('|S|'); title(sprintf('L = %d, rectangular window', L));
    fprintf('L = %2d (rect): %d peaks found in 0.2..0.35\n', L, countpeaks(S,f));
end
L = 64; m = 0:L-1;
hw = 0.5*(1 - cos(2*pi*m/(L-1)));        % = hann(L) (symmetric Hann window)
s  = (cos(0.25*pi*m) + cos(0.30*pi*m)) .* hw;
S  = abs(fft(s,Nfft));
subplot(4,1,4); plot(f,S,'LineWidth',1.1); grid on; xlim([0 0.6]);
xline(0.25,'r--'); xline(0.30,'r--');
xlabel('\omega/\pi'); ylabel('|S|'); title('L = 64, Hann window');
fprintf('L = 64 (Hann): %d peaks found in 0.2..0.35\n', countpeaks(S,f));
set(gcf,'Position',[100 100 700 900]);
exportgraphics(gcf,fullfile('figures','tone_resolution.png'),'Resolution',200);

%% verification of the hand calculations
fprintf('4-point DFT of {2,1,0,1}: %s\n', num2str(fft([2 1 0 1])));
xc = [1 2 3 4]; hc = [1 -1 0.5];
ycirc = real(ifft(fft(xc,4).*fft(hc,4)));
ylin  = conv(xc,hc);
y6    = real(ifft(fft(xc,6).*fft(hc,6)));
fprintf('circular conv (N=4)    : %s\n', num2str(ycirc));
fprintf('linear conv            : %s\n', num2str(ylin));
fprintf('DFT method with N = 6  : %s   (N >= 4+3-1 = 6)\n', num2str(y6,4));

function c = countpeaks(S,f)
% number of local maxima above half of the maximum in 0.2 < w/pi < 0.35
idx = find(f>0.2 & f<0.35); s = S(idx);
pk = s(2:end-1) > s(1:end-2) & s(2:end-1) > s(3:end) & s(2:end-1) > 0.5*max(s);
c = sum(pk);
end
