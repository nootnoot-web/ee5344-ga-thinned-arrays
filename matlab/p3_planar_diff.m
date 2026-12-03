%% EE 5344 Project - Part 3: GA thinning of a 10x10 planar array, difference beam
clear; close all; clc;
rdir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');   % results and figures go here
fdir = fullfile(rdir, 'figures');
if ~exist(fdir, 'dir'), mkdir(fdir); end
if exist(fullfile(rdir, 'results_p3.txt'), 'file'), delete(fullfile(rdir, 'results_p3.txt')); end
diary(fullfile(rdir, 'results_p3.txt'));
lam = 1; k = 2*pi/lam; d = lam/2; N = 10;
x = ((1:N) - (N+1)/2) * d;
[X, Y] = meshgrid(x, x);
S = sign(X);                            % 180 deg flip on the left half -> azimuth difference beam
M = 256;
[~, u] = af_fft(ones(N), M);
[U, V] = meshgrid(u, u);
cellAll = true(M);
cn = M/2 + 1;                           % column where u = 0 (the null)
Nmin = 60;
npop = 40; ngen = 150; pmut = 0.04;

%% GA: minimize the difference beam SLL over the whole uv cell
% the mirror symmetry makes the left and right halves cancel exactly at the null
bestD = 0;
for s = 1:3
    rng(s);
    [q, cv] = ga_thin(@(q) diffcost(q, S, cellAll, M, cn, Nmin), 25, npop, ngen, pmut);
    fprintf('Difference GA, seed %d: SLL = %.2f dB with %d elements on\n', s, cv(end), nnz(quad_full(q, 5, 5)));
    if cv(end) < bestD, bestD = cv(end); qD = q; convD = cv; end
end
onD = double(quad_full(qD, 5, 5));

%% benchmarks
full = ones(N);
nq = nnz(onD)/4;
rs = zeros(1, 20);
for i = 1:20
    q = false(1, 25); q(randperm(25, nq)) = true;
    rs(i) = sll_diff(af_fft(double(quad_full(q, 5, 5)).*S, M), cellAll, cn);
end
Afull = af_fft(full.*S, M); AD = af_fft(onD.*S, M);
fprintf('\nBroadside results\n');
fprintf('Full uniform:  %d on, difference SLL = %.2f dB\n', nnz(full), sll_diff(Afull, cellAll, cn));
fprintf('GA thinned:    %d on, difference SLL = %.2f dB, difference peak %.2f dB vs full\n', ...
    nnz(onD), sll_diff(AD, cellAll, cn), 20*log10(max(AD(:))/max(Afull(:))));
fprintf('Random thinning (%d on, 20 tries): mean SLL %.2f dB, best %.2f dB\n\n', nnz(onD), mean(rs), min(rs));

%% scan study in the xz plane (the tracking plane)
M2 = 512;
[~, u2] = af_fft(ones(N), M2); [U2, V2] = meshgrid(u2, u2);
vis2 = U2.^2 + V2.^2 <= 1;
ths = 0:5:45; th = -90:0.01:90;
bits = [0 6 5 4];                       % 0 = ideal phase shifters
arr = {full, onD}; names = {'Full uniform', 'GA thinned'};
res = zeros(2, numel(ths), 4);          % SLL, null depth (5 bit), null error (5 bit), peak loss
for a = 1:2
    for i = 1:numel(ths)
        us = sind(ths(i));
        W = arr{a}.*S.*exp(-1j*k*X*us);
        A = af_fft(W, M2);
        [~, ci] = min(abs(u2 - us));
        sl = sll_diff(A, vis2, ci);
        [nd, ne] = nullcheck(arr{a}.*S, X, us, 5, k, M2, th, ths(i));
        res(a, i, :) = [sl, nd, ne, 20*log10(max(A(:))/max(Afull(:)))];
    end
end
fprintf('Scan in the xz plane (5 bit phase shifters for the null columns)\n');
fprintf('%6s %28s %28s\n', 'theta', 'Full: SLL / null / null err', 'GA: SLL / null / null err');
for i = 1:numel(ths)
    fprintf('%6d   %7.2f / %7.2f / %6.3f   %7.2f / %7.2f / %6.3f\n', ths(i), res(1, i, 1:3), res(2, i, 1:3));
end

% null depth vs scan angle for different phase shifter bits
thf = 0:0.5:45;
nd = zeros(numel(bits), numel(thf));
for b = 1:numel(bits)
    for i = 1:numel(thf)
        nd(b, i) = nullcheck(onD.*S, X, sind(thf(i)), bits(b), k, M2, th, thf(i));
    end
end
fprintf('\nWorst null depth over 0-45 deg (GA array): ideal %.1f, 6 bit %.1f, 5 bit %.1f, 4 bit %.1f dB\n', max(nd, [], 2));

%% random amplitude/phase errors on the null (0.5 dB and 5 deg rms, 100 tries)
rng(10); ntry = 100; sc = [0 30];
ndE = zeros(2, numel(sc), ntry);
for a = 1:2
    for i = 1:numel(sc)
        us = sind(sc(i));
        w0 = arr{a}.*S.*exp(-1j*k*X*us);
        for t = 1:ntry
            e = 10.^(0.5*randn(N)/20) .* exp(1j*deg2rad(5)*randn(N));   % random error on each element
            W = w0.*e;
            A = af_fft(W, M2);
            ndE(a, i, t) = 20*log10(abs(sum(W(:).*exp(1j*k*X(:)*us))) / max(A(:)));
        end
    end
end
fprintf('\nNull depth with random amplitude/phase errors (median over %d tries)\n', ntry);
for i = 1:numel(sc)
    fprintf('  theta = %2d:  full %.1f dB,  GA %.1f dB\n', sc(i), median(ndE(1, i, :)), median(ndE(2, i, :)));
end
diary off;

%% figures
figure('Color', 'w', 'Position', [30 60 1000 330]);
subplot(1, 3, 1); imagesc(x, x, onD.*S); axis image xy; colormap(gca, [0.8 0.2 0.2; 1 1 1; 0 0.3 0.7]);
xlabel('x (\lambda)'); ylabel('y (\lambda)'); title(sprintf('GA layout, %d on (red = 180^o)', nnz(onD)));
subplot(1, 3, 2); plot(convD, 'LineWidth', 1.3); grid on;
xlabel('generation'); ylabel('best SLL (dB)'); title('GA convergence');
subplot(1, 3, 3);
for a = 1:2
    c = abs((arr{a}(:).*S(:)).' * exp(1j*k*X(:)*sind(th)));
    plot(th, 20*log10(c/max(abs(Afull(:)))), 'LineWidth', 1.2); hold on;
end
grid on; ylim([-50 0]); xlim([-90 90]); xlabel('\theta (deg)'); ylabel('|AF| (dB, vs full peak)');
legend(names, 'Location', 'south'); title('Broadside xz cut');
saveas(gcf, fullfile(fdir, 'p3_layout_cuts.png'));

uvis = cosd(0:360); vvis = sind(0:360);
figure('Color', 'w', 'Position', [30 60 900 380]);
sc = [0 30];
for i = 1:2
    A = af_fft(onD.*S.*exp(-1j*k*X*sind(sc(i))), M2);
    subplot(1, 2, i);
    contourf(U2, V2, max(20*log10(A/max(A(:))), -50), -50:5:0, 'LineColor', 'none'); hold on;
    plot(uvis, vvis, 'w--', 'LineWidth', 1.2);
    axis square; colorbar; caxis([-50 0]); xlabel('u'); ylabel('v');
    title(sprintf('GA difference beam, \\theta_s = %d (xz)', sc(i)));
end
saveas(gcf, fullfile(fdir, 'p3_uv_patterns.png'));

figure('Color', 'w', 'Position', [30 60 1000 360]);
subplot(1, 3, 1); plot(ths, res(:, :, 1).', '-o', 'LineWidth', 1.2); grid on;
xlabel('\theta_s (deg)'); ylabel('SLL (dB)'); legend(names); title('Difference SLL vs scan');
subplot(1, 3, 2); plot(thf, max(nd, -100).', 'LineWidth', 1.2); grid on; ylim([-105 0]);
xlabel('\theta_s (deg)'); ylabel('null depth (dB)'); legend('ideal', '6 bit', '5 bit', '4 bit', 'Location', 'southeast');
title('Null depth vs scan (GA array)');
subplot(1, 3, 3); plot(ths, res(:, :, 3).', '-o', 'LineWidth', 1.2); grid on;
xlabel('\theta_s (deg)'); ylabel('null position error (deg)'); legend(names); title('Null pointing, 5 bit');
saveas(gcf, fullfile(fdir, 'p3_scan.png'));

%% functions
function c = diffcost(q, S, region, M, cn, Nmin)
on = double(quad_full(q, 5, 5));
if nnz(on) < Nmin, c = 0; return; end
c = sll_diff(af_fft(on.*S, M), region, cn);
end

function [nd, ne] = nullcheck(w, X, us, nbit, k, M, th, ths)
% null depth (dB below the difference peak) at the scan direction and null position error (deg)
% nbit = 0 means ideal phase, otherwise the steering phase is rounded to nbit bits
p = -k*X*us;
if nbit > 0, dq = 2*pi/2^nbit; p = round(p/dq)*dq; end
W = w.*exp(1j*p);
A = af_fft(W, M);
nd = 20*log10(abs(sum(W(:).*exp(1j*k*X(:)*us))) / max(A(:)) + 1e-15);
near = abs(th - ths) < 5;                     % look for the null near the scan angle
tn = th(near);
c = abs(W(:).' * exp(1j*k*X(:)*sind(tn)));
[~, i] = min(c);
ne = tn(i) - ths;
end
