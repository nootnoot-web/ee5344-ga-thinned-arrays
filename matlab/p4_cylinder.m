%% EE 5344 Project - Part 4: 10x10 cylindrical array with a 4-column active sector
% 10 rings along z, 10 elements on each ring, lambda/2 spacing around and along the cylinder
clear; close all; clc;
rdir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');   % results and figures go here
fdir = fullfile(rdir, 'figures');
if ~exist(fdir, 'dir'), mkdir(fdir); end
if exist(fullfile(rdir, 'results_p4.txt'), 'file'), delete(fullfile(rdir, 'results_p4.txt')); end
diary(fullfile(rdir, 'results_p4.txt'));
lam = 1; k = 2*pi/lam;
Nc = 10; Nr = 10;
R = Nc*(lam/2)/(2*pi);                  % radius so the arc spacing is lambda/2
phc = 18 + 36*(0:Nc-1);                 % column angles (deg), the sector facing 0 uses +-18 and +-54
zr = ((1:Nr) - (Nr+1)/2) * lam/2;       % ring heights
az = -180:179; el = -90:90;             % 1 deg pattern grid
[AZ, EL] = meshgrid(az, el);
gridAll = true(size(AZ));
Nmin = 24;                              % keep at least 24 of the 40 sector elements on
fprintf('Cylinder radius = %.3f lambda, sector = 4 columns x 10 rings = 40 elements\n', R);

% active sector facing az = 0, and the element matrices for broadside and 45 deg up
[xe, ye, ze, pe] = sector(0, phc, zr, R);
Gb = cylG(xe, ye, ze, pe, 0, 0, AZ(:), EL(:), k);
Ge = cylG(xe, ye, ze, pe, 0, 45, AZ(:), EL(:), k);
Sz = sign(ze);                          % top half vs bottom half -> elevation difference beam
r0 = find(el == 0); r45 = find(el == 45);
pat = @(G, a) reshape(abs(G*a(:)), size(AZ));
% cost = worst SLL out of broadside and 45 deg up (so the design holds over the elevation scan)
sumc = @(q) cost2(q, @(a) max(sll_sum(pat(Gb, a), gridAll), sll_sum(pat(Ge, a), gridAll)), Nmin);
difc = @(q) cost2(q, @(a) max(sll_diff(pat(Gb, a.*Sz).', gridAll.', r0), ...
                             sll_diff(pat(Ge, a.*Sz).', gridAll.', r45)), Nmin);

%% GA (10 bits: 5 rings x 2 columns in one quadrant, mirrored up/down and left/right)
rng(1);
[qS, convS] = ga_thin(sumc, 10, 20, 40, 0.08);
[qD, convD] = ga_thin(difc, 10, 20, 40, 0.08);
onS = double(quad_full(qS, 5, 2)); onD = double(quad_full(qD, 5, 2));

% only 2^10 = 1024 options here, so we can check the GA against trying all of them
bS = 0; bD = 0;
for n = 0:1023
    q = dec2bin(n, 10) == '1';
    c = sumc(q); if c < bS, bS = c; end
    c = difc(q); if c < bD, bD = c; end
end
fprintf('Sum GA:        worst SLL = %.2f dB, %d on (best possible %.2f dB)\n', convS(end), nnz(onS), bS);
fprintf('Difference GA: worst SLL = %.2f dB, %d on (best possible %.2f dB)\n\n', convD(end), nnz(onD), bD);

%% benchmarks
full = ones(Nr, 4);
rsS = zeros(1, 20); rsD = zeros(1, 20);
for i = 1:20
    q = false(1, 10); q(randperm(10, nnz(onS)/4)) = true; rsS(i) = sumc(q);
    q = false(1, 10); q(randperm(10, nnz(onD)/4)) = true; rsD(i) = difc(q);
end
fprintf('Worst SLL over broadside and 45 deg up\n');
fprintf('%-14s %10s %12s %12s\n', 'Array', 'Sum (dB)', 'Diff (dB)', 'Gain (dB)');
fprintf('%-14s %10.2f %12.2f %12.2f\n', 'Full sector', sumc(true(1, 10)), difc(true(1, 10)), 0);
fprintf('%-14s %10.2f %12s %12.2f\n', 'GA sum', convS(end), '', 10*log10(nnz(onS)/40));
fprintf('%-14s %10s %12.2f %12.2f\n', 'GA diff', '', convD(end), 10*log10(nnz(onD)/40));
fprintf('Random thinning (20 tries, same # on): sum mean %.2f dB, diff mean %.2f dB\n\n', mean(rsS), mean(rsD));

%% elevation scan (beam stays at az = 0, same sector)
els = 0:5:45; elf = -90:0.05:90; azf = -180:0.05:180;
resE = zeros(3, numel(els), 3);       % full / GA sum / GA diff : SLL, HPBW, pointing (or null) error
for i = 1:numel(els)
    G = cylG(xe, ye, ze, pe, 0, els(i), AZ(:), EL(:), k);
    Gc = cylG(xe, ye, ze, pe, 0, els(i), zeros(size(elf(:))), elf(:), k);   % fine cut in elevation
    ri = find(el == els(i));
    arr = {full, onS, onD.*Sz};
    for a = 1:3
        if a < 3
            sl = sll_sum(pat(G, arr{a}), gridAll);
            c = abs(Gc*arr{a}(:)); cdB = 20*log10(c/max(c));
            [~, ip] = max(cdB); res3 = [sl, hpbw(elf, cdB), elf(ip) - els(i)];
        else
            sl = sll_diff(pat(G, arr{a}).', gridAll.', ri);
            c = abs(Gc*arr{a}(:)); near = abs(elf - els(i)) < 5;
            tn = elf(near); [~, in] = min(c(near)); res3 = [sl, NaN, tn(in) - els(i)];
        end
        resE(a, i, :) = res3;
    end
end
fprintf('Elevation scan at az = 0\n');
fprintf('%5s %22s %22s %22s\n', 'el', 'Full: SLL/HPBW/err', 'GA sum: SLL/HPBW/err', 'GA diff: SLL/null err');
for i = 1:numel(els)
    fprintf('%5d   %6.2f / %5.2f / %5.2f   %6.2f / %5.2f / %5.2f   %6.2f / %5.2f\n', els(i), ...
        resE(1, i, :), resE(2, i, :), resE(3, i, 1), resE(3, i, 3));
end

%% azimuth scan: switch to the 4 columns closest to the beam, then phase steer the rest
azs = 0:3:45;
resA = zeros(2, numel(azs), 3);
for i = 1:numel(azs)
    c0 = 36*round(azs(i)/36);            % sector center steps every 36 deg
    [xa, ya, za, pa] = sector(c0, phc, zr, R);
    G = cylG(xa, ya, za, pa, azs(i), 0, AZ(:), EL(:), k);
    Gc = cylG(xa, ya, za, pa, azs(i), 0, azf(:), zeros(size(azf(:))), k);
    arr = {full, onS};
    for a = 1:2
        sl = sll_sum(pat(G, arr{a}), gridAll);
        c = abs(Gc*arr{a}(:)); cdB = 20*log10(c/max(c));
        [~, ip] = max(cdB);
        resA(a, i, :) = [sl, hpbw(azf, cdB), azf(ip) - azs(i)];
    end
end
fprintf('\nAzimuth scan at el = 0 (sector switches at 18 deg)\n');
fprintf('%5s %24s %24s\n', 'az', 'Full: SLL/HPBW/err', 'GA sum: SLL/HPBW/err');
for i = 1:numel(azs)
    fprintf('%5d   %7.2f / %5.2f / %5.2f   %7.2f / %5.2f / %5.2f\n', azs(i), resA(1, i, :), resA(2, i, :));
end
diary off;

%% figures
figure('Color', 'w', 'Position', [30 60 1050 380]);
subplot(1, 3, 1);
[Pall, Zall] = meshgrid(phc, zr);
plot3(R*cosd(Pall(:)), R*sind(Pall(:)), Zall(:), '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10); hold on;
plot3(xe(onS == 1), ye(onS == 1), ze(onS == 1), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 5);
plot3(xe(onS == 0), ye(onS == 0), ze(onS == 0), 'rx', 'MarkerSize', 7, 'LineWidth', 1.5);
quiver3(0, 0, 0, 1.5, 0, 0, 'k', 'LineWidth', 1.5);
axis equal; grid on; view(35, 20); xlabel('x (\lambda)'); ylabel('y (\lambda)'); zlabel('z (\lambda)');
title('GA sum design (blue on, red off, arrow = beam)');
subplot(1, 3, 2);
imagesc(pe(1, :), zr, onS); axis xy; colormap(gca, [1 1 1; 0 0.3 0.7]);
xlabel('column angle (deg)'); ylabel('z (\lambda)'); title(sprintf('Sum layout, %d of 40 on', nnz(onS)));
subplot(1, 3, 3);
imagesc(pe(1, :), zr, onD.*Sz); axis xy; colormap(gca, [0.8 0.2 0.2; 1 1 1; 0 0.3 0.7]);
xlabel('column angle (deg)'); ylabel('z (\lambda)'); title(sprintf('Difference layout, %d on (red = 180^o)', nnz(onD)));
saveas(gcf, fullfile(fdir, 'p4_geometry.png'));

figure('Color', 'w', 'Position', [30 60 1050 640]);
pp = {Gb, full, 'Full sector, sum'; Gb, onS, 'GA sum, broadside'; Ge, onS, 'GA sum, 45 deg up'; ...
      Gb, onD.*Sz, 'GA difference, broadside'};
for i = 1:4
    A = pat(pp{i, 1}, pp{i, 2});
    subplot(2, 2, i);
    imagesc(az, el, max(20*log10(A/max(A(:))), -40)); axis xy; colorbar; caxis([-40 0]);
    xlim([-120 120]); xlabel('azimuth (deg)'); ylabel('elevation (deg)'); title(pp{i, 3});
end
sgtitle('Cylindrical array patterns (dB)');
saveas(gcf, fullfile(fdir, 'p4_patterns.png'));

figure('Color', 'w', 'Position', [30 60 1050 360]);
subplot(1, 3, 1); plot(els, resE(:, :, 1).', '-o', 'LineWidth', 1.2); grid on;
xlabel('elevation scan (deg)'); ylabel('SLL (dB)'); legend('Full sum', 'GA sum', 'GA diff'); title('SLL vs elevation scan');
subplot(1, 3, 2); plot(azs, resA(:, :, 1).', '-o', 'LineWidth', 1.2); grid on;
xlabel('azimuth scan (deg)'); ylabel('SLL (dB)'); legend('Full sum', 'GA sum'); title('SLL vs azimuth scan');
subplot(1, 3, 3); plot(azs, resA(:, :, 3).', '-o', 'LineWidth', 1.2); grid on;
xlabel('azimuth scan (deg)'); ylabel('pointing error (deg)'); legend('Full sum', 'GA sum'); title('Azimuth pointing error');
saveas(gcf, fullfile(fdir, 'p4_scan.png'));

figure('Color', 'w', 'Position', [30 60 700 360]);
plot(convS, 'LineWidth', 1.3); hold on; plot(convD, 'LineWidth', 1.3); grid on;
yline(bS, 'b--'); yline(bD, 'r--');
xlabel('generation'); ylabel('best worst-case SLL (dB)');
legend('sum GA', 'difference GA', 'sum best possible', 'diff best possible'); title('Cylinder GA convergence');
saveas(gcf, fullfile(fdir, 'p4_convergence.png'));

%% functions
function [xe, ye, ze, pe] = sector(c0, phc, zr, R)
% the 4 columns closest to angle c0 (deg); rows = rings, columns = columns in angle order
dp = mod(phc - c0 + 180, 360) - 180;
[~, idx] = sort(abs(dp));
cols = sort(dp(idx(1:4)));
[pe, ze] = meshgrid(c0 + cols, zr);
xe = R*cosd(pe); ye = R*sind(pe);
end

function G = cylG(xe, ye, ze, pe, azs, els, azv, elv, k)
% one column per element: element pattern * path phase * steering phase
% elements point straight out from the cylinder, cos pattern, zero behind
rx = cosd(elv).*cosd(azv); ry = cosd(elv).*sind(azv); rz = sind(elv);
sx = cosd(els)*cosd(azs); sy = cosd(els)*sind(azs); sz = sind(els);
ep = max(cosd(elv).*cosd(azv - pe(:).'), 0);
G = ep .* exp(1j*k*(rx*xe(:).' + ry*ye(:).' + rz*ze(:).')) .* ...
         exp(-1j*k*(sx*xe(:).' + sy*ye(:).' + sz*ze(:).'));
end

function c = cost2(q, f, Nmin)
a = double(quad_full(q, 5, 2));
if nnz(a) < Nmin, c = 0; return; end
c = f(a);
end
