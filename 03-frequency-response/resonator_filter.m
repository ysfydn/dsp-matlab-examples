%% Second-order resonator with a notch
% y[n] - 1.2y[n-1] + 0.72y[n-2] = x[n] + x[n-2]
% Impulse response, frequency response, poles/zeros and steady-state
% response to a sum of sinusoids (no toolbox needed: H(e^jw) is evaluated directly)
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end

b = [1 0 1];            % x[n] + x[n-2]
a = [1 -1.2 0.72];      % y[n] - 1.2y[n-1] + 0.72y[n-2]

%% impulse response 0<=n<=12
n = 0:12;
h = filter(b,a,double(n==0));
disp(table(n.', h.', 'VariableNames', {'n','h'}));
figure; stem(n,h,'filled'); grid on;
xlabel('n'); ylabel('h[n]'); title('Impulse response h[n], 0 \leq n \leq 12');
exportgraphics(gcf,fullfile('figures','impulse_response.png'),'Resolution',200);

%% frequency response H(e^{jw}) = (1 + e^{-j2w}) / (1 - 1.2e^{-jw} + 0.72e^{-j2w})
H = @(w) (1 + exp(-2j*w)) ./ (1 - 1.2*exp(-1j*w) + 0.72*exp(-2j*w));
w = linspace(-pi,pi,4001);
Hw = H(w);
figure;
subplot(2,1,1); plot(w/pi,abs(Hw),'LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('|H(e^{j\omega})|'); title('Magnitude response');
subplot(2,1,2); plot(w/pi,angle(Hw),'LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('\angle H(e^{j\omega}) [rad]'); title('Phase response');
exportgraphics(gcf,fullfile('figures','frequency_response.png'),'Resolution',200);

%% zeros, peak, poles
z = roots(b);  p = roots(a);
fprintf('Zeros : '); fprintf('%s  ', num2str(z.')); fprintf('\n');
fprintf('Zero angles (w/pi): %s   -> |H| = 0 at w = +-pi/2\n', num2str(angle(z.')/pi));
fprintf('Poles : '); fprintf('%s  ', num2str(p.')); fprintf('\n');
fprintf('|p| = %.4f, angle(p)/pi = %s\n', abs(p(1)), num2str(angle(p.')/pi));
[Hmax,im] = max(abs(Hw));
fprintf('Peak |H| = %.4f at w = %.4f rad (w/pi = %.4f, both +-)\n', Hmax, abs(w(im)), abs(w(im))/pi);
fprintf('|H(e^j0)| = %.4f,  |H(e^jpi/2)| = %.2e,  |H(e^jpi)| = %.4f\n', abs(H(0)), abs(H(pi/2)), abs(H(pi)));
figure; hold on; th = linspace(0,2*pi,400);
plot(cos(th),sin(th),'k:'); plot(real(z),imag(z),'bo','MarkerSize',10,'LineWidth',1.5);
plot(real(p),imag(p),'rx','MarkerSize',12,'LineWidth',1.5); axis equal; grid on;
xlabel('Re\{z\}'); ylabel('Im\{z\}'); title('Pole-zero plot'); legend('unit circle','zeros','poles');
exportgraphics(gcf,fullfile('figures','pole_zero.png'),'Resolution',200);

%% steady-state output for x[n] = 5 + 6cos(0.25pi n + pi/6) + 4cos(0.5pi n + pi/4)
w1 = 0.25*pi; w2 = 0.5*pi;
A0 = 5*real(H(0));
A1 = 6*abs(H(w1));  ph1 = pi/6 + angle(H(w1));
A2 = 4*abs(H(w2));  ph2 = pi/4 + angle(H(w2));
fprintf('H(e^j0)       = %.4f\n', H(0));
fprintf('H(e^j0.25pi)  = %.4f %+.4fj  -> |H| = %.4f, angle = %.4f rad (%.2f deg)\n', real(H(w1)), imag(H(w1)), abs(H(w1)), angle(H(w1)), angle(H(w1))*180/pi);
fprintf('H(e^j0.5pi)   = %.2e\n', abs(H(w2)));
fprintf('A0 = %.4f\nA1 = %.4f, phi1 = %.4f rad (%.2f deg)\nA2 = %.4f  (zero of H at 0.5pi)\n', A0, A1, ph1, ph1*180/pi, A2);
% numerical check by simulation
nn = 0:299;
xin = 5 + 6*cos(w1*nn + pi/6) + 4*cos(w2*nn + pi/4);
ysim = filter(b,a,xin);
yss  = A0 + A1*cos(w1*nn + ph1) + A2*cos(w2*nn + ph2);
fprintf('max|y_sim - y_ss| for n >= 200: %.2e\n', max(abs(ysim(nn>=200) - yss(nn>=200))));
figure; stem(nn(1:80),ysim(1:80),'filled'); hold on; plot(nn(1:80),yss(1:80),'r-','LineWidth',1.3);
grid on; xlabel('n'); ylabel('y[n]'); ylim([-30 85]);
legend('filter() output','steady-state formula','Location','north','Orientation','horizontal');
title('Output y[n] and steady-state expression');
exportgraphics(gcf,fullfile('figures','steady_state_output.png'),'Resolution',200);
