%% EE 5344 Project - Part 2: GA thinning of a 10x10 planar array for low SLL (sum beam)
clear; close all; clc;
rdir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');   % results and figures go here
fdir = fullfile(rdir, 'figures');
if ~exist(fdir, 'dir'), mkdir(fdir); end
if exist(fullfile(rdir, 'results_p2.txt'), 'file'), delete(fullfile(rdir, 'results_p2.txt')); end
diary(fullfile(rdir, 'results_p2.txt'));
lam = 1; k = 2*pi/lam; d = lam/2; N = 10;
x = ((1:N) - (N+1)/2) * d;
[X, Y] = meshgrid(x, x);
M = 256;                                % FFT size used inside the GA
[~, u] = af_fft(ones(N), M);
[U, V] = meshgrid(u, u);
cellAll = true(M);                      % the whole uv cell, -1 to 1 in u and v
vis = U.^2 + V.^2 <= 1;                 % visible region at broadside
Nmin = 60;                              % keep at least 60 of the 100 elements on
npop = 40; ngen = 150; pmut = 0.04;     % 25 bits (one quadrant, the rest is mirrored)

%% design A: minimize SLL over the whole uv cell (so it still holds when we scan)
bestA = 0;
for s = 1:3                             % a few seeds to check the GA is consistent
    rng(s);
    [q, cv] = ga_thin(@(q) sumcost(q, cellAll, M, Nmin), 25, npop, ngen, pmut);
    fprintf('Design A, seed %d: SLL = %.2f dB with %d elements on\n', s, cv(end), nnz(quad_full(q, 5, 5)));
    if cv(end) < bestA, bestA = cv(end); qA = q; convA = cv; end
end
onA = double(quad_full(qA, 5, 5));

%% design B: minimize SLL over the visible region at broadside only
rng(1);
[qB, convB] = ga_thin(@(q) sumcost(q, vis, M, Nmin), 25, npop, ngen, pmut);
onB = double(quad_full(qB, 5, 5));
fprintf('Design B: SLL (visible, broadside) = %.2f dB with %d elements on\n\n', convB(end), nnz(onB));

%% benchmarks
full = ones(N);
cheb = chebwin(N, 25) * chebwin(N, 25).';     % separable 25 dB Chebyshev taper
nq = nnz(onA)/4;                              % on elements per quadrant
rs = zeros(1, 20);
for i = 1:20                                  % random thinning, same number on
    q = false(1, 25); q(randperm(25, nq)) = true;
    rs(i) = sll_sum(af_fft(double(quad_full(q, 5, 5)), M), cellAll);
end

%% broadside table
arr = {full, onA, onB, cheb};
names = {'Full uniform', 'GA-A (whole cell)', 'GA-B (visible only)', 'Chebyshev 25 dB'};
fprintf('Broadside results\n');
fprintf('%-22s %6s %14s %14s %12s\n', 'Array', '# on', 'SLL cell (dB)', 'SLL vis (dB)', 'Gain (dB)');
for a = 1:numel(arr)
    A = af_fft(arr{a}, M);
    g = 10*log10(sum(arr{a}(:))^2 / sum(arr{a}(:).^2) / N^2);   % gain relative to full array
    fprintf('%-22s %6d %14.2f %14.2f %12.2f\n', names{a}, nnz(arr{a}), sll_sum(A, cellAll), sll_sum(A, vis), g);
end
fprintf('Random thinning (%d on, 20 tries): mean SLL %.2f dB, best %.2f dB\n\n', nnz(onA), mean(rs), min(rs));

%% scan study: theta = 0 to 45 deg in the xz and yz planes
M2 = 512;
[~, u2] = af_fft(ones(N), M2); [U2, V2] = meshgrid(u2, u2);
vis2 = U2.^2 + V2.^2 <= 1;
ths = 0:5:45; th = -90:0.01:90;
arr = {full, onA, onB}; names = names(1:3);
res = zeros(numel(arr), numel(ths), 3, 2);     % SLL, HPBW, pointing error for each plane
for a = 1:numel(arr)
    for pl = 1:2
        for i = 1:numel(ths)
            us = sind(ths(i))*(pl == 1); vs = sind(ths(i))*(pl == 2);
            W = arr{a} .* exp(-1j*k*(X*us + Y*vs));      % progressive phase to steer
            sl = sll_sum(af_fft(W, M2), vis2);
            if pl == 1, P = X; else, P = Y; end
            c = abs(W(:).' * exp(1j*k*P(:)*sind(th)));  % fine cut in the scan plane
            cdB = 20*log10(c/max(c));
            [~, ip] = max(cdB);
            res(a, i, :, pl) = [sl, hpbw(th, cdB), th(ip) - ths(i)];
        end
    end
end
pln = {'xz', 'yz'};
for pl = 1:2
    fprintf('Scan in the %s plane\n', pln{pl});
    fprintf('%8s', 'theta'); fprintf('%27s', names{:}); fprintf('\n');
    fprintf('%8s%s\n', '', repmat('     SLL /  HPBW / pt err', 1, 3));
    for i = 1:numel(ths)
        fprintf('%8d', ths(i));
        for a = 1:numel(arr)
            fprintf('    %7.2f / %5.2f / %5.2f', res(a, i, 1, pl), res(a, i, 2, pl), res(a, i, 3, pl));
        end
        fprintf('\n');
    end
    fprintf('\n');
end
diary off;

%% figures
figure('Color', 'w', 'Position', [30 60 1000 330]);
subplot(1, 3, 1); imagesc(x, x, onA); axis image xy; colormap(gca, [1 1 1; 0 0.3 0.7]);
xlabel('x (\lambda)'); ylabel('y (\lambda)'); title(sprintf('GA-A layout, %d on', nnz(onA)));
subplot(1, 3, 2); imagesc(x, x, onB); axis image xy; colormap(gca, [1 1 1; 0 0.3 0.7]);
xlabel('x (\lambda)'); ylabel('y (\lambda)'); title(sprintf('GA-B layout, %d on', nnz(onB)));
subplot(1, 3, 3); plot(convA, 'LineWidth', 1.3); hold on; plot(convB, 'LineWidth', 1.3); grid on;
xlabel('generation'); ylabel('best SLL (dB)'); legend('GA-A', 'GA-B'); title('GA convergence');
saveas(gcf, fullfile(fdir, 'p2_layouts.png'));

uvis = cosd(0:360); vvis = sind(0:360);
figure('Color', 'w', 'Position', [30 60 900 760]);
pk = {onA, 0; onA, 45; onB, 0; onB, 45}; tn = {'GA-A', 'GA-A', 'GA-B', 'GA-B'};
for i = 1:4
    W = pk{i, 1} .* exp(-1j*k*X*sind(pk{i, 2}));
    A = af_fft(W, M2); AdB = max(20*log10(A/max(A(:))), -50);
    subplot(2, 2, i);
    contourf(U2, V2, AdB, -50:5:0, 'LineColor', 'none'); hold on;
    plot(uvis, vvis, 'w--', 'LineWidth', 1.2);
    axis square; colorbar; caxis([-50 0]); xlabel('u'); ylabel('v');
    title(sprintf('%s, \\theta_s = %d (xz), SLL = %.1f dB', tn{i}, pk{i, 2}, sll_sum(A, vis2)));
end
sgtitle('Sum patterns in uv-space (dashed circle = visible region)');
saveas(gcf, fullfile(fdir, 'p2_uv_patterns.png'));

figure('Color', 'w', 'Position', [30 60 650 420]);
cs = {full, onA, cheb};
for a = 1:3
    c = abs(cs{a}(:).' * exp(1j*k*X(:)*sind(th)));
    plot(th, 20*log10(c/max(c)), 'LineWidth', 1.2); hold on;
end
grid on; ylim([-50 0]); xlim([-90 90]); xlabel('\theta (deg)'); ylabel('|AF| (dB)');
legend('Full uniform', 'GA-A thinned', 'Chebyshev 25 dB', 'Location', 'south');
title('Broadside xz-plane cut');
saveas(gcf, fullfile(fdir, 'p2_cuts.png'));

figure('Color', 'w', 'Position', [30 60 1000 360]);
for pl = 1:2
    subplot(1, 3, pl);
    plot(ths, squeeze(res(:, :, 1, pl)).', '-o', 'LineWidth', 1.2); grid on;
    xlabel('scan angle \theta_s (deg)'); ylabel('SLL (dB)'); ylim([-22 -8]);
    title(['SLL vs scan, ' pln{pl} ' plane']); legend(names, 'Location', 'northwest');
end
subplot(1, 3, 3);
plot(ths, squeeze(res(:, :, 2, 1)).', '-o', 'LineWidth', 1.2); grid on;
xlabel('scan angle \theta_s (deg)'); ylabel('HPBW (deg)'); title('Beamwidth vs scan, xz plane');
legend(names, 'Location', 'northwest');
saveas(gcf, fullfile(fdir, 'p2_scan.png'));

%% cost for the GA
function c = sumcost(q, region, M, Nmin)
on = double(quad_full(q, 5, 5));
if nnz(on) < Nmin, c = 0; return; end   % too few elements on, bad design
c = sll_sum(af_fft(on, M), region);
end
