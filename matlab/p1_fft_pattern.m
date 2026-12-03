%% EE 5344 Project - Part 1: 2D FFT array factor in uv-space and check vs direct sum
clear; close all; clc;
rdir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');   % results and figures go here
fdir = fullfile(rdir, 'figures');
if ~exist(fdir, 'dir'), mkdir(fdir); end
if exist(fullfile(rdir, 'results_p1.txt'), 'file'), delete(fullfile(rdir, 'results_p1.txt')); end
diary(fullfile(rdir, 'results_p1.txt'));
lam = 1; k = 2*pi/lam; d = lam/2; N = 10;
x = ((1:N) - (N+1)/2) * d;
[X, Y] = meshgrid(x, x);        % rows = y, columns = x
M = 512;                        % FFT size (zero padding gives a fine uv grid)
floorDB = -60;

%% uniform 10x10, broadside and scanned to theta = 30, phi = 45
ths = 30; phs = 45;
us = sind(ths)*cosd(phs); vs = sind(ths)*sind(phs);
Ws = {ones(N), exp(-1j*k*(X*us + Y*vs))};
lbl = {'broadside', sprintf('scanned (\\theta = %d, \\phi = %d)', ths, phs)};
AdB = cell(1, 2); DdB = cell(1, 2);
for c = 1:2
    tic; [A, u] = af_fft(Ws{c}, M); tf = toc;
    [U, V] = meshgrid(u, u);
    % same grid points with direct summation over the elements
    tic;
    D = zeros(M);
    for n = 1:N^2
        D = D + Ws{c}(n) * exp(1j*k*(X(n)*U + Y(n)*V));
    end
    D = abs(D); td = toc;
    AdB{c} = 20*log10(A/max(A(:)));
    DdB{c} = 20*log10(D/max(D(:)));
    err = max(abs(max(AdB{c}(:), floorDB) - max(DdB{c}(:), floorDB)));
    fprintf('case %d: max |FFT - direct| = %.1e dB, FFT time %.4f s, direct time %.3f s\n', ...
        c, err, tf, td);
end
[U, V] = meshgrid(u, u);
uvis = cosd(0:360); vvis = sind(0:360);    % visible region boundary

diary off;

%% plots
figure('Color', 'w', 'Position', [30 60 950 750]);
for c = 1:2
    subplot(2, 2, c);
    contourf(U, V, max(AdB{c}, floorDB), floorDB:5:0, 'LineColor', 'none');
    hold on; plot(uvis, vvis, 'w--', 'LineWidth', 1.2);
    axis square; colorbar; caxis([floorDB 0]);
    xlabel('u'); ylabel('v'); title(['FFT |AF| (dB), ' lbl{c}]);
end
subplot(2, 2, 3);
surf(U(1:2:end, 1:2:end), V(1:2:end, 1:2:end), max(AdB{1}(1:2:end, 1:2:end), floorDB), 'EdgeColor', 'none');
view(40, 35); caxis([floorDB 0]); zlim([floorDB 0]);
xlabel('u'); ylabel('v'); zlabel('|AF| (dB)'); title('3D view, broadside');
subplot(2, 2, 4);
i0 = find(u == 0);
plot(u, AdB{1}(i0, :), 'b', 'LineWidth', 1.5); hold on;
plot(u(1:8:end), DdB{1}(i0, 1:8:end), 'ro', 'MarkerSize', 4);
grid on; ylim([floorDB 0]); xlabel('u'); ylabel('|AF| (dB)');
legend('2D FFT', 'direct sum', 'Location', 'south'); title('Cut at v = 0, broadside');
sgtitle('Uniform 10x10 array, \lambda/2 spacing (dashed circle = visible region)');
saveas(gcf, fullfile(fdir, 'p1_fft_check.png'));
